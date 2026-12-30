#include "parse.hpp"
#include <cctype>
#include <fstream>
#include <set>
#include <stdexcept>

using namespace std;

Parse::Parse(const string& path) {
    ifstream input(path);
    if (!input) throw runtime_error("Cannot open alignment: " + path);

    const string alphabet = "ACGTRYSWKMBDHVN-?";
    set<string> seen;
    string line;
    while (getline(input, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.find_first_not_of(" \t") == string::npos) continue;
        if (line.front() == '>') {
            const auto start = line.find_first_not_of(" \t", 1);
            if (start == string::npos) throw runtime_error("Empty FASTA header");
            string header = line.substr(start, line.find_last_not_of(" \t") - start + 1);
            string id = header.substr(0, header.find_first_of(" \t"));
            if (!seen.insert(id).second) throw runtime_error("Duplicate FASTA ID: " + id);
            ids.push_back(header);
            sequences.emplace_back();
            continue;
        }
        if (ids.empty()) throw runtime_error("Expected aligned FASTA with > headers");
        for (unsigned char ch : line) {
            if (isspace(ch)) continue;
            char base = static_cast<char>(toupper(ch));
            if (alphabet.find(base) == string::npos)
                throw runtime_error("Invalid DNA character in " + ids.back());
            sequences.back().push_back(base);
        }
    }
    if (input.bad() || ids.empty()) throw runtime_error("Unreadable or empty FASTA: " + path);
    for (size_t i = 0; i < ids.size(); ++i) {
        if (sequences[i].empty()) throw runtime_error("Empty sequence: " + ids[i]);
        if (sequences[i].size() != sequences.front().size())
            throw runtime_error("Unequal alignment length: " + ids[i]);
    }
}

vector<string> Parse::retainedFasta(const vector<int>& excluded) const {
    vector<bool> skip(ids.size(), false);
    for (int i : excluded) skip.at(i) = true;
    vector<string> records;
    for (size_t i = 0; i < ids.size(); ++i)
        if (!skip[i]) records.push_back(">" + ids[i] + "\n" + sequences[i] + "\n");
    return records;
}
