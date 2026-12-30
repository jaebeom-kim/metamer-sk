// Minimal FASTA reader (plain text).
#pragma once
#include <fstream>
#include <stdexcept>
#include <string>

namespace msk {

// Calls fn(header, sequence) for each record.
template <typename Fn>
void read_fasta(const std::string& path, Fn&& fn) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::string line, name, seq;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (!line.empty() && line[0] == '>') {
            if (!name.empty()) fn(name, seq);
            name = line.substr(1);
            seq.clear();
        } else {
            seq += line;
        }
    }
    if (!name.empty()) fn(name, seq);
}

}  // namespace msk
