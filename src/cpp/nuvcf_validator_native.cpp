// Native genotype validation for vcf-validator's private record stream.
// All original bytes are retained. Unsupported records are decoded by Perl.
#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <limits>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

namespace {
const size_t max_record_bytes = 8u * 1024u * 1024u;
const size_t batch_bytes = 8u * 1024u * 1024u;
const size_t batch_records = 1024;

struct Record {
    std::string text;
    std::string counts;
    bool site_ok = false;
};

struct Field {
    std::string number, type;
    size_t index;
};

// This parser accepts only simple, explicit declarations. Perl independently
// parses the unchanged header and must agree with every declaration before a
// native site proof can suppress any Perl validation.
struct Schema {
    std::unordered_map<std::string, Field> info;
    bool limited = false;
    void observe(const std::string& line) {
        if (limited || line.compare(0, 8, "##INFO=<")) return;
        std::unordered_map<std::string, std::string> attrs;
        size_t p = 8;
        bool closed = false;
        while (p < line.size()) {
            size_t equals = line.find('=', p);
            if (equals == std::string::npos) return;
            std::string key = line.substr(p, equals - p), value;
            p = equals + 1;
            if (p < line.size() && line[p] == '"') {
                ++p;
                bool quote = false;
                while (p < line.size()) {
                    char c = line[p++];
                    if (c == '\\') {
                        if (p >= line.size()) return;
                        value += c; value += line[p++];
                    } else if (c == '"') { quote = true; break; }
                    else value += c;
                }
                if (!quote) return;
            } else {
                size_t end = line.find_first_of(",>", p);
                if (end == std::string::npos) return;
                value = line.substr(p, end - p); p = end;
            }
            if (key.empty() || attrs.count(key)) return;
            attrs[key] = value;
            if (p >= line.size()) return;
            if (line[p] == '>') { ++p; closed = true; break; }
            if (line[p++] != ',') return;
        }
        if (!closed || (p != line.size() && line.substr(p) != "\n")) return;
        if (!attrs.count("ID") || !attrs.count("Number") || !attrs.count("Type") ||
            !attrs.count("Description")) return;
        const std::string& id = attrs["ID"];
        if (id.empty() || id.size() > 256) return;
        for (char c : id)
            if (!((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') ||
                  (c >= '0' && c <= '9') || c == '_' || c == '.' || c == '-'))
                return;
        const std::string& number = attrs["Number"];
        if (number != "." && number != "A" && number != "R" && number != "G") {
            if (number.empty() || number.size() > 7) return;
            for (char c : number) if (c < '0' || c > '9') return;
        }
        const std::string& type = attrs["Type"];
        if (type != "Integer" && type != "Float" && type != "Character" &&
            type != "String" && type != "Flag") return;
        size_t index = info.count(id) ? info[id].index : info.size();
        if (index >= 4096) { info.clear(); limited = true; return; }
        info[id] = Field{number, type, index};
    }
    void emit() const {
        std::fputc('S', stdout);
        for (const auto& item : info)
            std::fprintf(stdout, "\t%s\t%s\t%s", item.first.c_str(),
                         item.second.number.c_str(), item.second.type.c_str());
        std::fputc('\n', stdout);
    }
};

bool decimal(const std::string& s, size_t begin, size_t end, bool integer) {
    if (end == begin + 1 && s[begin] == '.') return true;
    if (begin < end && s[begin] == '-') ++begin;
    size_t whole = 0, fraction = 0;
    while (begin < end && s[begin] >= '0' && s[begin] <= '9') { ++begin; ++whole; }
    if (integer) return whole && begin == end;
    bool point = begin < end && s[begin] == '.';
    if (point) {
        ++begin;
        while (begin < end && s[begin] >= '0' && s[begin] <= '9') { ++begin; ++fraction; }
    }
    if (!whole && !fraction) return false;
    if (begin == end) return true;
    if ((s[begin] != 'e' && s[begin] != 'E') || (point && !fraction)) return false;
    ++begin;
    if (begin < end && (s[begin] == '+' || s[begin] == '-')) ++begin;
    size_t exponent = begin;
    while (begin < end && s[begin] >= '0' && s[begin] <= '9') ++begin;
    return begin > exponent && begin == end;
}

bool valid_info(const std::string& s, size_t begin, size_t end, size_t nalt,
                const std::string& an, const std::string& ac, const Schema& schema) {
    if (end == begin + 1 && s[begin] == '.') return true;
    if (begin == end) return false;
    std::vector<unsigned char> seen(schema.info.size(), 0);
    while (begin < end) {
        size_t stop = s.find(';', begin);
        if (stop == std::string::npos || stop > end) stop = end;
        size_t equals = s.find('=', begin);
        bool has_value = equals != std::string::npos && equals < stop;
        size_t key_end = has_value ? equals : stop;
        const std::string key = s.substr(begin, key_end - begin);
        auto it = schema.info.find(key);
        if (it == schema.info.end()) return false;
        const Field& field = it->second;
        if (seen[field.index]++) return false;
        if (!has_value) {
            if (field.number != "0" || field.type != "Flag") return false;
        } else {
            if (field.number == "0" || equals + 1 == stop) return false;
            if (s.find('=', equals + 1) < stop) return false;
            size_t value = equals + 1, count = 0;
            bool missing = stop == value + 1 && s[value] == '.';
            if (key == "AN" && s.compare(value, stop - value, an)) return false;
            if (key == "AC" && s.compare(value, stop - value, ac)) return false;
            while (value < stop) {
                size_t comma = s.find(',', value);
                if (comma == std::string::npos || comma > stop) comma = stop;
                if (comma == value) return false;
                if (field.type == "Integer" && !decimal(s, value, comma, true)) return false;
                if (field.type == "Float" && !decimal(s, value, comma, false)) return false;
                if (field.type == "Character" && comma != value + 1) return false;
                ++count;
                if (comma == stop) break;
                value = comma + 1;
                if (value == stop) return false;
            }
            if (!missing && field.number != ".") {
                size_t expected;
                if (field.number == "A") expected = nalt ? nalt : 1;
                else if (field.number == "R") expected = nalt ? nalt + 1 : 1;
                else if (field.number == "G") expected = nalt ? (nalt+1)*(nalt+2)/2 : 1;
                else expected = std::strtoul(field.number.c_str(), NULL, 10);
                if (count != expected) return false;
            }
        }
        if (stop == end) break;
        begin = stop + 1;
        if (begin == end) return false;
    }
    return true;
}

char upper_base(char c) { return c >= 'a' && c <= 'z' ? c - 'a' + 'A' : c; }

bool site_proof(const std::string& s, const size_t tabs[9], size_t nalt,
                const std::string& an, const std::string& ac, const Schema& schema) {
    size_t begin = 0;
    for (unsigned i = 0; i < 9; ++i) {
        if (tabs[i] == begin) return false;
        begin = tabs[i] + 1;
    }
    for (size_t p = 0; p < tabs[0]; ++p)
        if (s[p] == ':' || static_cast<unsigned char>(s[p]) <= 32 ||
            static_cast<unsigned char>(s[p]) >= 127) return false;
    for (size_t p = tabs[0] + 1; p < tabs[1]; ++p)
        if (s[p] < '0' || s[p] > '9') return false;
    for (size_t p = tabs[1] + 1; p < tabs[2]; ++p)
        if (static_cast<unsigned char>(s[p]) <= 32 || static_cast<unsigned char>(s[p]) >= 127)
            return false;
    std::string ref = s.substr(tabs[2] + 1, tabs[3] - tabs[2] - 1);
    for (char& c : ref) {
        c = upper_base(c);
        if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != 'N') return false;
    }
    std::vector<std::string> alts;
    begin = tabs[3] + 1;
    if (nalt) while (begin < tabs[4]) {
        size_t stop = s.find(',', begin);
        if (stop == std::string::npos || stop > tabs[4]) stop = tabs[4];
        std::string alt = s.substr(begin, stop - begin);
        for (char& c : alt) c = upper_base(c);
        if (alt == ref || std::find(alts.begin(), alts.end(), alt) != alts.end()) return false;
        alts.push_back(std::move(alt));
        begin = stop + 1;
    }
    begin = tabs[4] + 1;
    if (s[begin] == '-' || !decimal(s, begin, tabs[5], false)) return false;
    const std::string filter = s.substr(tabs[5] + 1, tabs[6] - tabs[5] - 1);
    if (filter != "." && filter != "PASS") return false;
    return valid_info(s, tabs[6] + 1, tabs[7], nalt, an, ac, schema);
}

bool allele(const std::string& s, size_t begin, size_t end, size_t nalt,
            unsigned& value, bool& missing) {
    missing = end == begin + 1 && s[begin] == '.';
    if (missing) return true;
    if (begin == end || (end > begin + 1 && s[begin] == '0')) return false;
    unsigned v = 0;
    for (size_t p = begin; p < end; ++p) {
        const unsigned digit = static_cast<unsigned char>(s[p]) - '0';
        if (digit > 9 || v > (nalt - std::min<size_t>(digit, nalt)) / 10)
            return false;
        v = v * 10 + digit;
        if (v > nalt) return false;
    }
    value = v;
    return true;
}

void validate(Record& row, const Schema& schema) {
    const std::string& s = row.text;
    size_t end = s.size();
    if (end && s[end - 1] == '\n') --end;
    // Restrict this path to unambiguous, complete GT-only records.
    size_t tabs[9], pos = 0;
    for (unsigned i = 0; i < 9; ++i) {
        pos = s.find('\t', pos);
        if (pos == std::string::npos || pos >= end) return;
        tabs[i] = pos++;
    }
    if (tabs[8] - tabs[7] != 3 || s.compare(tabs[7] + 1, 2, "GT")) return;
    // Empty/trailing ALT elements have Perl split semantics that differ from
    // a comma count. Restrict acceptance to ordinary sequence alleles or ".".
    const size_t alt_begin = tabs[3] + 1, alt_end = tabs[4];
    if (alt_begin == alt_end) return;
    if (!(alt_end == alt_begin + 1 && s[alt_begin] == '.')) {
        bool base = false;
        for (size_t p = alt_begin; p < alt_end; ++p) {
            const char c = s[p];
            if (c == ',') { if (!base) return; base = false; }
            else if (c == 'A' || c == 'C' || c == 'G' || c == 'T' || c == 'N' ||
                     c == 'a' || c == 'c' || c == 'g' || c == 't' || c == 'n')
                base = true;
            else return;
        }
        if (!base) return;
    }
    size_t nalt = 1;
    if (tabs[4] - tabs[3] == 2 && s[tabs[3] + 1] == '.') nalt = 0;
    else {
        for (size_t p = tabs[3] + 1; p < tabs[4]; ++p)
            if (s[p] == ',') ++nalt;
    }
    if (nalt > 4096) return;
    std::vector<unsigned long long> ac(nalt + 1, 0);
    unsigned long long an = 0;
    size_t samples = 0;
    pos = tabs[8] + 1;
    while (pos <= end) {
        size_t stop = s.find('\t', pos);
        if (stop == std::string::npos || stop > end) stop = end;
        size_t split = pos;
        while (split < stop && s[split] != '/' && s[split] != '|') ++split;
        unsigned a = 0, b = 0;
        bool am = false, bm = true;
        if (!allele(s, pos, split, nalt, a, am)) return;
        if (split < stop && !allele(s, split + 1, stop, nalt, b, bm)) return;
        if (!am) { ++an; ++ac[a]; }
        if (!bm) { ++an; ++ac[b]; }
        ++samples;
        if (stop == end) break;
        pos = stop + 1;
    }
    const std::string an_text = std::to_string(an);
    row.counts = std::to_string(samples) + "\t" + an_text + "\t";
    std::string ac_text;
    if (!nalt) ac_text = "0";
    for (size_t i = 1; i <= nalt; ++i) {
        if (i > 1) ac_text += ',';
        ac_text += std::to_string(ac[i]);
    }
    row.counts += ac_text;
    row.site_ok = site_proof(s, tabs, nalt, an_text, ac_text, schema);
}

void emit(const Record& row) {
    const bool newline = !row.text.empty() && row.text.back() == '\n';
    std::fputc(row.counts.empty() ? 'F' : row.site_ok ? 'C' : 'N', stdout);
    std::fputc(newline ? '1' : '0', stdout);
    std::fputc('\t', stdout);
    if (!row.counts.empty()) {
        std::fwrite(row.counts.data(), 1, row.counts.size(), stdout);
        std::fputc('\t', stdout);
    }
    std::fwrite(row.text.data(), 1, row.text.size(), stdout);
    if (!newline) std::fputc('\n', stdout);
}

// A fixed-size batch is shared by all workers. The main thread is worker zero;
// --workers includes it, so 16 never creates 16 workers plus a busy producer.
class Batch {
    std::vector<std::thread> threads;
    std::mutex mutex;
    std::condition_variable start, finished;
    std::vector<Record>* rows = NULL;
    const Schema& schema;
    unsigned width, generation = 0, complete = 0;
    bool stopping = false;
    std::exception_ptr failure;
    void process(unsigned id) {
        for (size_t i = id; i < rows->size(); i += width) validate((*rows)[i], schema);
    }
    void worker(unsigned id) {
        unsigned seen = 0;
        for (;;) {
            std::unique_lock<std::mutex> lock(mutex);
            start.wait(lock, [&] { return stopping || generation != seen; });
            if (stopping) return;
            seen = generation;
            lock.unlock();
            try { process(id); }
            catch (...) {
                std::lock_guard<std::mutex> guard(mutex);
                if (!failure) failure = std::current_exception();
            }
            lock.lock();
            ++complete;
            if (complete == width - 1) finished.notify_one();
        }
    }
public:
    explicit Batch(unsigned count, const Schema& fields) : schema(fields), width(count) {
        try {
            // Reserve before starting threads: an allocation failure must not
            // destroy a temporary or existing joinable std::thread.
            threads.reserve(width - 1);
            for (unsigned id = 1; id < width; ++id)
                threads.emplace_back(&Batch::worker, this, id);
        } catch (...) {
            // No input has been consumed and no batch was submitted. Join
            // every thread that did start, then use the same serial processor.
            {
                std::lock_guard<std::mutex> lock(mutex);
                stopping = true;
            }
            start.notify_all();
            for (std::thread& thread : threads)
                if (thread.joinable()) thread.join();
            threads.clear();
            stopping = false;
            width = 1;
        }
    }
    ~Batch() {
        { std::lock_guard<std::mutex> lock(mutex); stopping = true; }
        start.notify_all();
        for (std::thread& thread : threads) thread.join();
    }
    void run(std::vector<Record>& input) {
        if (input.empty()) return;
        {
            std::lock_guard<std::mutex> lock(mutex);
            rows = &input; complete = 0; failure = std::exception_ptr(); ++generation;
        }
        start.notify_all();
        try { process(0); }
        catch (...) {
            std::lock_guard<std::mutex> guard(mutex);
            if (!failure) failure = std::current_exception();
        }
        {
            std::unique_lock<std::mutex> lock(mutex);
            finished.wait(lock, [&] { return complete == width - 1; });
            if (failure) std::rethrow_exception(failure);
        }
        for (const Record& row : input) emit(row);
        input.clear();
    }
};
}

int main(int argc, char** argv) {
    unsigned workers = 1;
    if (argc != 2) return 2;
    char* tail = NULL;
    unsigned long requested = std::strtoul(argv[1], &tail, 10);
    if (!tail || *tail || requested < 1 || requested > 16) return 2;
    workers = static_cast<unsigned>(requested);
    try {
        Schema schema;
        Batch batch(workers, schema);
        bool in_header = true;
        std::vector<Record> rows;
        std::string line;
        size_t queued = 0;
        char chunk[65536];
        // Fixed-size input chunks cap native storage even when one record is
        // huge. Binary bytes are preserved for the legacy error path as well.
        bool passthrough = false;
        size_t bytes;
        while ((bytes = std::fread(chunk, 1, sizeof(chunk), stdin)) != 0) {
            size_t begin = 0;
            while (begin < bytes) {
                const char* lf = static_cast<const char*>(
                    std::memchr(chunk + begin, '\n', bytes - begin));
                const size_t stop = lf ? static_cast<size_t>(lf - chunk) + 1 : bytes;
                const size_t length = stop - begin;
                if (passthrough) {
                    std::fwrite(chunk + begin, 1, length, stdout);
                    if (lf) { passthrough = false; std::fputs("Z1\n", stdout); }
                } else {
                    line.append(chunk + begin, length);
                    if (line.size() > max_record_bytes) {
                        batch.run(rows); queued = 0;
                        if (in_header && !line.empty() && line[0] != '#') {
                            schema.emit(); in_header = false;
                        }
                        // L records end with a separate newline-status suffix.
                        std::fputs("L\t", stdout);
                        std::fwrite(line.data(), 1, line.size(), stdout);
                        line.clear();
                        passthrough = !lf;
                        if (lf) std::fputs("Z1\n", stdout);
                    } else if (lf) {
                        if (in_header) {
                            if (!line.empty() && line[0] == '#') schema.observe(line);
                            else {
                                batch.run(rows); queued = 0;
                                schema.emit(); in_header = false;
                            }
                        }
                        queued += line.size();
                        rows.push_back(Record());
                        rows.back().text.swap(line);
                        line.clear();
                        if (queued >= batch_bytes || rows.size() >= batch_records) {
                            batch.run(rows); queued = 0;
                        }
                    }
                }
                begin = stop;
            }
        }
        if (std::ferror(stdin)) return 3;
        if (passthrough) std::fputs("\nZ0\n", stdout);
        if (!line.empty()) {
            if (in_header) { batch.run(rows); schema.emit(); in_header = false; }
            rows.push_back(Record()); rows.back().text.swap(line);
        }
        batch.run(rows);
        std::fputs("E\n", stdout);
        return std::fflush(stdout) || std::ferror(stdout) ? 3 : 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "vcf-validator native stream: %s\n", e.what());
        return 3;
    }
}
