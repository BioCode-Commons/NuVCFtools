package NuFaidxPrefetch;
use strict;
use warnings;
use IPC::Open3 ();
use IO::Select ();
use Symbol ();
use Errno ();
use POSIX ();

# A second-level window never changes FaSlice's original cache boundaries.
use constant WINDOW => 65536;
use constant OUTPUT_LIMIT => 131072;

sub signature
{
    my ($path)=@_;
    return unless -f $path && -r $path;
    my @s=stat($path);
    return unless @s;
    return join(':',@s[0,1,2,7,9,10]);
}

sub get
{
    my ($fa,$chr,$pos)=@_;
    # Open3 cannot wire an external child's stdout through a scalar Perl handle.
    # Preserve the original command path for nonstandard input/output handles.
    my ($input_fd,$output_fd)=(fileno(STDIN),fileno(STDOUT));
    return unless defined($input_fd) && $input_fd==0
        && defined($output_fd) && $output_fd==1;
    return unless exists($$fa{chr_lengths}) && defined($chr) && defined($pos)
        && $chr =~ /\A[A-Za-z0-9_.-]+\z/ && $pos =~ /\A[1-9][0-9]*\z/
        && $pos <= 2147483647 && defined($$fa{size})
        && $$fa{size} =~ /\A[1-9][0-9]*\z/ && $$fa{size} <= WINDOW
        && defined($$fa{file}) && $$fa{file} =~ /\A[A-Za-z0-9_.\/-]+\z/
        && $$fa{file} !~ /\.(?:gz|bgz|bgzf)\z/i;
    my $name=$chr;
    $name =~ s/^chr//;
    $name=$$fa{chr_naming}.$name;
    my $length=$$fa{chr_lengths}{$name};
    return unless defined($length) && $length =~ /\A[0-9]+\z/
        && $length <= 2147483647;
    my $last=$pos+$$fa{size};
    # The legacy fetch itself must be in bounds, even if get_slice asks for less.
    return if $last>$length;
    my $signature=signature($$fa{file});
    my $index_signature=signature("$$fa{file}.fai");
    return unless defined($signature) && defined($index_signature);
    $signature .= '/'.$index_signature;
    my $cache=$$fa{prefetched_window};
    if (!$cache || $$cache{signature} ne $signature || $$cache{chr} ne $name
        || $pos<$$cache{from} || $last>$$cache{to})
    {
        my $end=$pos+WINDOW;
        $end=$length if $end>$length;
        my $raw=read_window($$fa{file},"$name:$pos-$end");
        return unless defined $raw;
        return unless $raw =~ s/\A>\Q$name\E:\Q$pos\E-\Q$end\E\n//;
        $raw =~ s/\n//g;
        return unless length($raw)==$end-$pos+1 && $raw =~ /\A[ACGTNacgtn]+\z/;
        $cache=$$fa{prefetched_window}={signature=>$signature,chr=>$name,
            from=>$pos,to=>$end,sequence=>$raw};
    }
    return substr($$cache{sequence},$pos-$$cache{from},$$fa{size}+1);
}

# Rejected speculative children are always killed/reaped. Their diagnostics are
# discarded; the unchanged real fetch then reports the original error in order.
sub read_window
{
    my ($file,$region)=@_;
    my ($input,$output,$error,$pid);
    my $data='';
    my $status;
    my $ok=eval {
        $error=Symbol::gensym();
        $pid=IPC::Open3::open3($input,$output,$error,'-');
        if ($pid==0) {
            # The worker parent can capture Perl STDERR in a scalar. Its glob
            # then has no fd2, so explicitly wire the external child's fd2.
            local $SIG{__WARN__}=sub {};
            eval {
                my $fd=fileno(STDERR);
                die 'missing speculative stderr' unless defined $fd;
                my $result=POSIX::dup2($fd,2);
                die 'duplicate speculative stderr' unless defined($result) && $result>=0;
                exec {'samtools'} 'samtools','faidx',$file,$region;
            };
            POSIX::_exit(127);
        }
        close($input) or die 'close speculative stdin';
        my $readers=IO::Select->new($output,$error);
        my $error_fd=fileno($error);
        while ($readers->count) {
            for my $fh ($readers->can_read) {
                my $n=sysread($fh,my $buffer,8192);
                if (!defined $n) { next if $! == Errno::EINTR(); die 'read speculative faidx'; }
                if (!$n) { $readers->remove($fh); close($fh) or die 'close speculative output'; next; }
                die 'speculative faidx diagnostic' if fileno($fh)==$error_fd;
                die 'speculative faidx output limit' if length($data)+$n>OUTPUT_LIMIT;
                $data.=$buffer;
            }
        }
        while (1) {
            my $wait=waitpid($pid,0);
            next if $wait<0 && $! == Errno::EINTR();
            die 'wait speculative faidx' unless $wait==$pid;
            $status=$?; undef $pid; last;
        }
        die 'speculative faidx failure' if $status;
        1;
    };
    if (defined $pid) {
        kill 'KILL',$pid;
        for my $fh ($input,$output,$error) { close($fh) if defined($fh) && defined(fileno($fh)); }
        while (1) {
            my $wait=waitpid($pid,0);
            next if $wait<0 && $! == Errno::EINTR();
            last;
        }
    }
    return $ok ? $data : undef;
}
1;
