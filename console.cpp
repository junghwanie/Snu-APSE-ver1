#include "console.hpp"
#include "Spread.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>

using namespace std;

namespace {
bool yes(const string& prompt) {
    cout << prompt << " ([y]/[n])? ";
    char reply;
    return cin >> reply && reply == 'y';
}

string directory() {
    cout << "Enter the storage path >> ";
    string path;
    if (!getline(cin >> ws, path) || path.empty()) throw runtime_error("Missing output directory");
    if (path.back() != '/') path += '/';
    return path;
}

double parseCutoff(const string& text) {
    istringstream in(text);
    double cutoff;
    char extra;
    if (!(in >> cutoff) || in >> extra || !isfinite(cutoff) || cutoff < 0 || cutoff > 1)
        throw runtime_error("Expected cutoff in [0,1]");
    return cutoff;
}

void trim(const Report& frequencies, const Parse& data) {
    double cutoff = 0.2;
    bool custom = false;
    vector<int> excluded;
    for (;;) {
        excluded = excludedTaxa(frequencies, cutoff);
        cout << "\nThe Cutoff Value of GAP Frequencies: " << cutoff << "\nTaxon: ";
        for (int i : excluded) cout << data.ids[i] << ' ';
        cout << "\n" << excluded.size() << " of " << data.ids.size();
        if (yes(" taxa will be trimmed. Right")) break;
        custom = true;
        cout << ">> Enter the Cutoff Value: ";
        string text;
        cin >> text;
        cutoff = parseCutoff(text);
    }
    const auto retained = data.retainedFasta(excluded);
    if (retained.empty()) throw runtime_error("Filter would remove all taxa");
    ostringstream out;
    for (const auto& record : retained) out << record;
    cout << "******* Modified Multiple Aligned File *******\n" << out.str();
    if (yes("Output file"))
        saveNew(directory() + (custom ? "Revised_Multiple.fas" : "Multiple.fas"), out.str());
}
}

void runInteractive() {
    do {
        cout << "\n************** Connection System  **************\n\n"
                "                    For APSE                    \n\n"
                ">> Choose The Menu To Calculate Systematic Error\n\n"
                "1. C Value\n2. Skew Value\n3. Base Frequencies\n4. RCFV value\n"
                "5. Shared Missing Data\n9. Exit\nEnter the Number and Press Return >>";
        int choice;
        if (!(cin >> choice) || choice == 9) return;
        if (choice < 1 || choice > 5) throw runtime_error("Invalid menu selection");
        cout << "Enter your multiple alignment file(aligned DNA FASTA) >>";
        string path;
        getline(cin >> ws, path);
        const Parse data(path);
        Calvalue cal(data.sequences);
        const auto report = calculate(static_cast<Metric>(choice), cal);
        display(report, data, path);
        if (report.metric == Metric::Frequencies && yes("Trim GAP frequencies?"))
            trim(report, data);
        else if (yes("Output file"))
            saveText(report, data, directory());
    } while (yes("Return"));
}

int runCli(int argc, char** argv) {
    const string usage = "apse <c|skew|freq|rcfv|missing|all> INPUT [--output FILE] [--gap-cutoff FRACTION]";
    const string metric = argv[1];
    if (metric == "--help") {
        cout << usage << "\nDefault: TSV to stdout, no filtering. Excludes GAP >= cutoff before analysis.\n";
        return 0;
    }
    if (argc < 3) throw runtime_error(usage);
    const array<string, 5> names = {{"c", "skew", "freq", "rcfv", "missing"}};
    vector<Metric> selected;
    for (size_t i = 0; i < names.size(); ++i)
        if (metric == "all" || names[i] == metric) selected.push_back(static_cast<Metric>(i + 1));
    if (selected.empty()) throw runtime_error(usage);
    string output;
    double cutoff = -1;
    for (int i = 3; i < argc; i += 2) {
        const string option = argv[i];
        if (i + 1 >= argc || !*argv[i+1]) throw runtime_error(usage);
        if (option == "--output" && output.empty()) output = argv[i+1];
        else if (option == "--gap-cutoff" && cutoff < 0) cutoff = parseCutoff(argv[i+1]);
        else throw runtime_error(usage);
    }
    Parse data(argv[2]);
    if (cutoff >= 0) {
        Calvalue original(data.sequences);
        auto excluded = excludedTaxa(calculate(Metric::Frequencies, original), cutoff);
        if (excluded.size() == data.ids.size()) throw runtime_error("Filter would remove all taxa");
        for (auto i = excluded.rbegin(); i != excluded.rend(); ++i) {
            data.ids.erase(data.ids.begin() + *i);
            data.sequences.erase(data.sequences.begin() + *i);
        }
    }
    ostringstream buffer;
    ostream& out = output.empty() ? cout : buffer;
    out << "version\tinput\tgap_exclude_ge\ttaxa\tsites\tmetric\ttaxon\tpartner\tdenominator\tvalue\n";
    Calvalue cal(data.sequences);
    Matrix shared;
    for (Metric m : selected) {
        // In all mode C runs first and fills the triangle consumed by Missing.
        const auto report = calculate(m, cal, metric == "all" ? &shared : nullptr);
        writeTsv(out, report, data, argv[2], cutoff, cal);
    }
    if (!output.empty()) saveNew(output, buffer.str());
    return 0;
}
