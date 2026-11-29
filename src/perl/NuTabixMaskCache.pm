package NuTabixMaskCache;

use strict;
use warnings;

# Optional exact-query cache for fill-fs. The second input handle supplies only
# hints: the real parser and renderer always consume and print each record.
# Neither a hint nor a failed speculative query can change a legacy query.
my $LIMIT = 131072;
my $MAX_REGIONS = 128;
my $MAX_OPERATIONS = 8192;

sub new
{
    my ($class,$file,$length,$vcf_masks,$bed_masks,$vcf) = @_;
    local ($!,$?,$@);
    return unless defined($file) && -f $file && $length <= 2147483647;
    my @masks = ((map { ['vcf',$_] } @{$vcf_masks || []}),
                 (map { ['bed',$_] } @{$bed_masks || []}));
    return unless @masks && @masks <= 16;
    # Only the reviewed VCF4 methods are pure enough for speculative hints.
    return unless $vcf;
    my $normalize_pos=$vcf->can('normalize_alleles_pos');
    my $normalize=$vcf->can('normalize_alleles');
    return unless $normalize_pos && $normalize
        && $normalize_pos == \&Vcf4_0::normalize_alleles_pos
        && $normalize == \&Vcf4_0::normalize_alleles;
    # Legacy commands interpolate these names into a shell. Do not change that
    # behavior for names whose shell interpretation differs from an argv entry.
    return if grep { !defined($_->[1]) || $_->[1] !~ /\A(?!-)[A-Za-z0-9_.\/-]+\z/ } @masks;
    open(my $fh,'<',$file) or return;
    binmode($fh);
    my $magic = '';
    my $n=sysread($fh,$magic,2);
    return unless defined($n) && $n == 2 && $magic ne "\x1f\x8b";
    seek($fh,0,0) or return;
    return bless {fh=>$fh,buffer=>'',length=>$length,masks=>\@masks,vcf=>$vcf},$class;
}

sub region
{
    my ($chr,$from,$to) = @_;
    return unless defined($chr) && $chr =~ /\A[A-Za-z0-9_.]+\z/;
    return unless $from =~ /\A[1-9][0-9]*\z/ && $to =~ /\A[1-9][0-9]*\z/
        && $from <= $to && $to <= 2147483647;
    return "$chr:$from-$to";
}

# sysread deliberately avoids readline's global line-counter/last-handle state.
sub next_hint
{
    my ($self) = @_;
    while (1) {
        my $end = index($self->{buffer},"\n");
        if ($end >= 0) {
            return substr($self->{buffer},0,$end+1,'');
        }
        if ($self->{eof}) { my $last=$self->{buffer}; $self->{buffer}=''; return $last; }
        my $n = sysread($self->{fh},my $chunk,8192);
        die "hint read failed\n" unless defined($n);
        if (!$n) { $self->{eof}=1; next; }
        $self->{buffer} .= $chunk;
        die "oversized hint\n" if length($self->{buffer}) > $LIMIT;
    }
}

sub hints
{
    my ($self,$actual) = @_;
    return $self->task_hints($actual) if exists($self->{tasks});
    my @regions = ($actual);
    my %seen = ($actual=>1);
    my $bytes = 0;
    while (@regions < $MAX_REGIONS && !$self->{hints_done}) {
        my $line = $self->next_hint;
        if (!defined($line) || $line eq '') { $self->{hints_done}=1; last; }
        $bytes += length($line);
        last if $bytes > $LIMIT;
        next if $line =~ /^#/;
        # These are only hints. Reuse the parser's pure allele-normalization
        # method on local canonical allele strings; never parse another record.
        my @f = split(/\t/,$line,6);
        last unless @f == 6 && $f[1] =~ /\A[1-9][0-9]*\z/
            && $f[1] <= 2147483647 && $f[3] =~ /\A[ACGTN]{1,4096}\z/;
        my ($alt)=split(/,/,$f[4],2);
        last unless defined($alt) && $alt =~ /\A[ACGTN]{1,4096}\z/;
        my ($off,$ref)=$self->{vcf}->normalize_alleles_pos($f[3],$alt);
        my $pos=$f[1]+$off;
        my $r=region($f[0],$pos-$self->{length},$pos+length($ref)-1+$self->{length});
        last unless defined($r);
        push @regions,$r unless $seen{$r}++;
    }
    return \@regions;
}

# Keep only arguments consumed by apply_mask, in the iterator's original order.
# Tabix itself still determines REF/END and BED overlap membership.
sub mask_operation
{
    my ($type,$line) = @_;
    return if $line =~ /\r/;
    $line =~ s/\n\z//;
    my @f = split(/\t/,$line,9);
    if ($type eq 'vcf') {
        return unless @f >= 8 && $f[1] =~ /\A[1-9][0-9]*\z/
            && $f[1] <= 2147483647 && $f[3] =~ /\A[ACGTNacgtn]+\z/;
        return [$f[1],$f[3]];
    }
    return unless @f >= 3 && $f[1] =~ /\A(?:0|[1-9][0-9]*)\z/
        && $f[2] =~ /\A(?:0|[1-9][0-9]*)\z/
        && $f[1] <= $f[2] && $f[2] <= 2147483647;
    return [$f[1],$f[2]];
}

sub query
{
    my ($self,$type,$file,$regions,$budget) = @_;
    require IPC::Open3;
    require IO::Select;
    require Symbol;
    my ($pid,$in,$out);
    my $err = Symbol::gensym();
    my @results = map { '' } @$regions;
    my $ok = eval {
        $pid = IPC::Open3::open3($in,$out,$err,
            'tabix','--separate-regions','--cache','1',$file,@$regions);
        close($in);
        my $readers = IO::Select->new($out,$err);
        my $err_fd = fileno($err);
        my %index; @index{@$regions} = (0..$#$regions);
        my ($pending,$current,$previous) = ('',undef,-1);
        while ($readers->count) {
            for my $fh ($readers->can_read) {
                my $n = sysread($fh,my $chunk,8192);
                if (!defined($n)) {
                    next if $!{EINTR};
                    die "mask query read failed\n";
                }
                if (!$n) { $readers->remove($fh); close($fh); next; }
                die "mask query diagnostic\n" if fileno($fh)==$err_fd;
                $pending .= $chunk;
                while ((my $end=index($pending,"\n")) >= 0) {
                    my $line=substr($pending,0,$end+1,'');
                    if ($line =~ /\A#([^\n]+)\n\z/) {
                        my $r=$1;
                        die "unexpected region marker\n"
                            if !exists($index{$r}) || $index{$r} <= $previous;
                        $current=$previous=$index{$r};
                    }
                    else {
                        my $op=mask_operation($type,$line);
                        die "unsupported mask row\n" if !defined($current) || !$op;
                        $budget->{bytes} += length($op->[0])+length($op->[1])+2;
                        die "mask cache limit\n" if ++$budget->{operations} > $MAX_OPERATIONS
                            || $budget->{bytes} > $LIMIT;
                        $results[$current] .= join("\t",@$op)."\n";
                    }
                }
                die "oversized mask row\n" if length($pending) > $LIMIT;
            }
        }
        die "incomplete mask row\n" if length($pending);
        1;
    };
    # Cleanup is unconditional, including warnings/exceptions after open3.
    # Rejected speculation has no output to preserve; never wait for a rejected
    # child to drain a huge result or to cooperate with SIGTERM.
    kill 'KILL',$pid if !$ok && defined($pid);
    for my $fh ($in,$out,$err) { close($fh) if defined($fh) && defined(fileno($fh)); }
    return unless defined($pid);
    my $wait;
    do { $wait=waitpid($pid,0); } while ($wait < 0 && $!{EINTR});
    return unless $ok && $wait==$pid && $?==0;
    return \@results;
}

sub get
{
    my ($self,$chr,$from,$to) = @_;
    return if $self->{disabled};
    local ($!,$?,$@);
    # Scalar or remapped standard handles are not safe for Open3's fd wiring.
    # An unavailable cache entry takes the unchanged legacy command path.
    my ($input_fd,$output_fd,$error_fd)=(fileno(STDIN),fileno(STDOUT),fileno(STDERR));
    return unless defined($input_fd) && $input_fd==0
        && defined($output_fd) && $output_fd==1
        && defined($error_fd) && $error_fd==2;
    my $actual=region($chr,$from,$to);
    return unless defined($actual);
    if (!exists($self->{cache}{$actual})) {
        # Invalid/unsupported speculation is tried only once. This also avoids
        # repeatedly paying for rejected batches on dense or malformed masks.
        delete($self->{cache});
        my $ok=eval {
            local $SIG{__WARN__}=sub { die @_ };
            my $regions=$self->hints($actual);
            my %cache=map { $_=>[] } @$regions;
            my %queried;
            my $budget={bytes=>0,operations=>0};
            for my $mask (@{$self->{masks}}) {
                my ($type,$file)=@$mask;
                my $key="$type\0$file";
                my $rows=$queried{$key} ||= $self->query($type,$file,$regions,$budget);
                die "mask prefetch rejected\n" unless $rows;
                for my $i (0..$#$regions) {
                    # Repeated mask-list entries are intentionally applied again.
                    push @{$cache{$regions->[$i]}},[$type,$file,$rows->[$i]];
                }
            }
            $self->{cache}=\%cache;
            1;
        };
        if (!$ok) {
            $self->{disabled}=1;
            delete($self->{cache});
            return;
        }
    }
    return $self->{cache}{$actual};
}


# Worker tasks already own normalized coordinates and prepared flank strings.
# Never read the main input or invoke diagnostic-emitting task accessors here.
sub new_for_tasks
{
    my ($class,$tasks,$vcf_masks,$bed_masks) = @_;
    local ($!,$?,$@);
    my @masks = ((map { ['vcf',$_] } @{$vcf_masks || []}),
                 (map { ['bed',$_] } @{$bed_masks || []}));
    return unless @masks && @masks <= 16;
    return if grep { !defined($_->[1]) || $_->[1] !~ /\A(?!-)[A-Za-z0-9_.\/-]+\z/ } @masks;
    return bless {tasks=>$tasks,task_index=>0,masks=>\@masks},$class;
}

sub task_hints
{
    my ($self,$actual) = @_;
    my @regions = ($actual);
    my %seen = ($actual=>1);
    my $bytes = length($actual);
    die "oversized actual region\n" if $bytes > $LIMIT;
    while (@regions < $MAX_REGIONS && $self->{task_index} < @{$self->{tasks}}) {
        my $item=$self->{tasks}[$self->{task_index}];
        # Never look beyond an unconsumed diagnostic. Actual consumption still
        # prints warnings/throws errors at the original point in the worker loop.
        last if defined($item->[3]);
        my $task=$item->[1];
        if (!defined($task)) { $self->{task_index}++; next; }
        last if defined($item->[2]) && length($item->[2]);
        $self->{task_index}++;
        my ($hline,$from,$to)=@$task;
        my $r=region($hline->{chr},$from,$to);
        last unless defined($r);
        $bytes += length($r);
        last if $bytes > $LIMIT;
        push @regions,$r unless $seen{$r}++;
    }
    return \@regions;
}

1;
