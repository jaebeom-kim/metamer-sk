// Sequence reader: FASTA or FASTQ, plain or gzip (zlib gzopen handles
// uncompressed files transparently). FASTQ assumed 4-line records.
#pragma once
#include <stdexcept>
#include <string>
#include <vector>
#include <zlib.h>

namespace msk {

namespace detail {
class GzLines {
public:
    explicit GzLines(const std::string& path) {
        f_ = gzopen(path.c_str(), "rb");
        if (!f_) throw std::runtime_error("cannot open " + path);
        gzbuffer(f_, 1 << 20);
    }
    ~GzLines() { if (f_) gzclose(f_); }
    GzLines(const GzLines&) = delete;
    GzLines& operator=(const GzLines&) = delete;

    bool next(std::string& line) {
        line.clear();
        char buf[1 << 16];
        bool got = false;
        while (gzgets(f_, buf, sizeof buf)) {
            got = true;
            line += buf;
            if (!line.empty() && line.back() == '\n') {
                line.pop_back();
                break;
            }
        }
        if (!line.empty() && line.back() == '\r') line.pop_back();
        return got;
    }

private:
    gzFile f_ = nullptr;
};
}  // namespace detail

// Calls fn(header, sequence) for each record of a FASTA/FASTQ(.gz) file.
template <typename Fn>
void read_fasta(const std::string& path, Fn&& fn) {
    detail::GzLines in(path);
    std::string line;
    if (!in.next(line)) return;
    if (!line.empty() && line[0] == '@') {
        // FASTQ: 4-line records
        std::string name, seq, plus, qual;
        while (true) {
            name = line.substr(1);
            if (!in.next(seq)) break;
            if (!in.next(plus) || !in.next(qual))
                throw std::runtime_error("truncated FASTQ record in " + path);
            fn(name, seq);
            if (!in.next(line)) break;
            if (line.empty()) break;
            if (line[0] != '@')
                throw std::runtime_error("malformed FASTQ in " + path);
        }
        return;
    }
    // FASTA (multi-line sequences)
    std::string name, seq;
    bool have = false;
    do {
        if (!line.empty() && line[0] == '>') {
            if (have) fn(name, seq);
            name = line.substr(1);
            seq.clear();
            have = true;
        } else if (have) {
            seq += line;
        }
    } while (in.next(line));
    if (have) fn(name, seq);
}

// Bound the input buffered for parallel scanning. A record longer than the
// base limit is processed whole so rolling windows stay within each record.
template <typename Fn>
void read_fasta_batches(const std::string& path, Fn&& fn) {
    constexpr size_t max_records = 4096;
    constexpr size_t max_bases = 256 * 1024;
    size_t bases = 0;
    std::vector<std::string> records;
    records.reserve(max_records);
    auto flush = [&] {
        if (records.empty()) return;
        fn(records);
        records.clear();
        bases = 0;
    };
    read_fasta(path, [&](const std::string&, const std::string& seq) {
        if (seq.size() > max_bases - bases) flush();
        records.push_back(seq);
        bases += seq.size();
        if (records.size() == max_records || bases >= max_bases) flush();
    });
    flush();
}

}  // namespace msk
