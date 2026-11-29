// Native record kernel for vcf-subset. Header parsing, diagnostics and uncommon
// records stay in the Perl front end. This helper accepts only a bounded batch.
#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <utility>

namespace {
struct Slice {
    const char* data;
    size_t size;
    std::string str() const { return std::string(data, size); }
    bool is(const char* text) const {
        return size == std::strlen(text) && std::memcmp(data, text, size) == 0;
    }
};

std::vector<std::string> split(const std::string& text, char separator) {
    std::vector<std::string> out;
    size_t begin = 0;
    for (size_t i = 0; i <= text.size(); ++i) {
        if (i == text.size() || text[i] == separator) {
            out.push_back(text.substr(begin, i - begin));
            begin = i + 1;
        }
    }
    return out;
}

bool bases(const Slice& value) {
    if (!value.size) return false;
    for (size_t i = 0; i < value.size; ++i) {
        const char c = value.data[i];
        if (c != 'A' && c != 'C' && c != 'G' && c != 'T' && c != 'N') return false;
    }
    return true;
}

struct Options {
    size_t column_count;
    bool trim, exclude_ref, keep_uncalled, replace_with_ref;
    std::vector<size_t> selected;
    std::set<std::string> missing_info_defaults;
};

// Return false before emitting anything if the legacy parser must handle a row.
bool subset(const std::string& line, const Options& options, std::string& output) {
    if (line.empty() || line[0] == '#') return false;
    std::vector<Slice> fields;
    fields.reserve(options.column_count);
    size_t start = 0;
    for (size_t i = 0; i <= line.size(); ++i) {
        if (i < line.size() && (line[i] == '\r' || line[i] == '\0')) return false;
        if (i == line.size() || line[i] == '\t') {
            if (i == start) return false; // Empty columns have legacy warnings.
            fields.push_back({line.data() + start, i - start});
            start = i + 1;
        }
    }
    if (fields.size() != options.column_count || fields.size() < 10 ||
        !fields[8].is("GT") || !bases(fields[3]) ||
        !(bases(fields[4]) || fields[4].is("."))) return false;
    const std::string reference = fields[3].str();
    const std::string alternate = fields[4].str();
    if (reference == alternate) return false;
    const std::string filter = fields[6].str();
    if (filter.front() == ';' || filter.back() == ';' ||
        filter.find(";;") != std::string::npos) return false;

    std::vector<std::string> genotypes;
    genotypes.reserve(options.selected.size());
    bool has_call = false, has_alt = false;
    size_t allele_number = 0, allele_count = 0;
    for (size_t column : options.selected) {
        const Slice gt = fields[column];
        // Haploid and diploid canonical GTs only. Polyploids and noncanonical
        // indices go through the existing parser, including its diagnostics.
        if (gt.size != 1 && gt.size != 3) return false;
        if (gt.size == 3 && gt.data[1] != '/' && gt.data[1] != '|') return false;
        bool called = false;
        std::string value = gt.str();
        for (size_t i = 0; i < gt.size; i += 2) {
            const char allele = gt.data[i];
            if (allele != '.' && allele != '0' && allele != '1') return false;
            if (allele == '1' && alternate == ".") return false;
            called = called || allele != '.';
            has_alt = has_alt || allele == '1';
        }
        has_call = has_call || called;
        if (!called && options.replace_with_ref) {
            for (size_t i = 0; i < value.size(); i += 2) value[i] = '0';
        }
        for (size_t i = 0; i < value.size(); i += 2) {
            allele_number += value[i] != '.';
            allele_count += value[i] == '1';
        }
        genotypes.push_back(std::move(value));
    }
    if ((!has_call && !options.keep_uncalled) || (!has_alt && options.exclude_ref)) {
        output.clear();
        return true;
    }

    // Match Vcf.pm's last-value-wins INFO hash and lexically sorted formatting.
    std::map<std::string, std::string> info;
    bool recalculate = false;
    std::vector<std::string> entries = split(fields[7].str(), ';');
    while (!entries.empty() && entries.back().empty()) entries.pop_back();
    for (const std::string& entry : entries) {
        if (entry.empty()) return false;
        const size_t equal = entry.find('=');
        const std::string key = entry.substr(0, equal);
        if (key.empty() || (key == "." && equal != std::string::npos)) return false;
        if (key == "AC" || key == "AN") {
            recalculate = true;
            continue;
        }
        std::string value;
        if (equal != std::string::npos) {
            const size_t next = entry.find('=', equal + 1);
            value = entry.substr(equal + 1, next == std::string::npos ?
                std::string::npos : next - equal - 1);
        }
        if (equal != std::string::npos) info[key] = key + "=" + value;
        else if (options.missing_info_defaults.count(key)) info[key] = key + "=.";
        else if (key != ".") info[key] = key;
    }
    entries.clear();
    for (const auto& entry : info) entries.push_back(entry.second);
    if (recalculate) {
        entries.push_back("AC=" + std::to_string(allele_count));
        entries.push_back("AN=" + std::to_string(allele_number));
    }
    std::sort(entries.begin(), entries.end());
    output.clear();
    for (size_t i = 0; i < 7; ++i) {
        if (i) output += '\t';
        if (i == 4 && options.trim && !has_alt) output += '.';
        else output.append(fields[i].data, fields[i].size);
    }
    output += '\t';
    if (entries.empty()) output += '.';
    for (size_t i = 0; i < entries.size(); ++i) {
        if (i) output += ';';
        output += entries[i];
    }
    output += "\tGT";
    for (const std::string& gt : genotypes) {
        output += '\t';
        output += gt;
    }
    output += '\n';
    return true;
}
}

static int run_batch(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    // Internal protocol: count trim exclude keep replace default-info selected.
    if (argc != 8) return 1;
    Options options;
    options.column_count = std::strtoull(argv[1], nullptr, 10);
    options.trim = std::string(argv[2]) == "1";
    options.exclude_ref = std::string(argv[3]) == "1";
    options.keep_uncalled = std::string(argv[4]) == "1";
    options.replace_with_ref = std::string(argv[5]) == "1";
    for (const std::string& key : split(argv[6], ',')) {
        if (!key.empty()) options.missing_info_defaults.insert(key);
    }
    for (const std::string& value : split(argv[7], ',')) {
        const size_t column = std::strtoull(value.c_str(), nullptr, 10);
        if (value.empty() || column < 9 || column >= options.column_count) return 1;
        options.selected.push_back(column);
    }
    // Read the complete bounded request before replying: the two pipes cannot
    // deadlock when both the input and output exceed the operating-system buffer.
    const size_t max_batch_bytes = 32U * 1024U * 1024U;
    std::string input, buffer(65536, '\0');
    while (std::cin) {
        std::cin.read(&buffer[0], buffer.size());
        const size_t count = static_cast<size_t>(std::cin.gcount());
        if (input.size() + count > max_batch_bytes) return 1;
        input.append(buffer.data(), count);
    }
    if (!std::cin.eof()) return 1;
    size_t begin = 0;
    while (begin < input.size()) {
        size_t end = input.find('\n', begin);
        if (end == std::string::npos) end = input.size();
        const std::string line = input.substr(begin, end - begin);
        std::string output;
        if (subset(line, options, output)) {
            if (output.empty()) std::cout << "D\n";
            else std::cout << 'N' << output;
        } else {
            std::cout << "P\n"; // The caller still owns the original row.
        }
        begin = end + 1;
    }
    return std::cout ? 0 : 1;
}

int main(int argc, char** argv) {
    // The front end retries the unchanged Perl path on any helper failure.
    // Do not leak native implementation diagnostics into the legacy output.
    try { return run_batch(argc, argv); }
    catch (...) { return 1; }
}
