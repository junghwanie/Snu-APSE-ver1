#include "Spread.hpp"
#include "calvalue.hpp"
#include <array>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>

using namespace std;

namespace {
const double na = numeric_limits<double>::quiet_NaN();

string number(double value, int precision = 4) {
    if (!isfinite(value)) return "NA";
    ostringstream out;
    out << fixed << setprecision(precision) << value;
    return out.str();
}

vector<double> columnMeans(const vector<vector<double>>& rows) {
    vector<double> means(rows.front().size(), 0.0);
    vector<size_t> counts(means.size(), 0);
    for (const auto& row : rows)
        for (size_t i = 0; i < means.size(); ++i)
            if (isfinite(row[i])) {
                means[i] += row[i];
                ++counts[i];
            }
    for (size_t i = 0; i < means.size(); ++i)
        means[i] = counts[i] ? means[i] / counts[i] : na;
    return means;
}

void writeValues(ostream& out, const vector<double>& values) {
    for (size_t i = 0; i < values.size(); ++i) {
        if (i) out << ' ';
        out << number(values[i]);
    }
    out << '\n';
}

void writeRows(ostream& out, const Report& report, const Parse& data) {
    for (size_t i = 0; i < report.rows.size(); ++i) {
        if (report.metric == Metric::Missing) {
            for (size_t j = 0; j < report.rows.size(); ++j) out << number(report.shared(i, j)) << ' ';
            out << '\n';
        } else {
            out << data.ids[i] << ' ';
            writeValues(out, report.rows[i]);
        }
    }
}
}

Report calculate(Metric metric, Calvalue& cal, Matrix* shared) {
    Report r{metric, {}, {}};
    switch (metric) {
    case Metric::C: {
        vector<double> factors;
        cal.pairwise(&factors, shared);
        for (double v : factors) r.rows.push_back({v});
        break;
    }
    case Metric::Skew:
        r.rows = cal.v_skew();
        r.summary = columnMeans(r.rows);
        break;
    case Metric::Frequencies:
        r.rows = cal.nuc_freq();
        r.summary = columnMeans(r.rows);
        break;
    case Metric::Rcfv: {
        const auto parts = cal.rcfv_value();
        for (double v : parts) r.rows.push_back({v});
        r.summary = {accumulate(parts.begin(), parts.end(), 0.0)};
        break;
    }
    case Metric::Missing: {
        if (shared && !shared->empty()) r.rows.swap(*shared);
        else cal.pairwise(nullptr, &r.rows);
        const size_t n = r.rows.size();
        // First n entries are row means excluding self, last is the grand mean.
        r.summary.assign(n + 1, 0.0);
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j)
                if (i != j) r.summary[i] += r.shared(i, j);
            r.summary[i] = n > 1 ? r.summary[i] / (n - 1) : na;
            r.summary.back() += r.summary[i] / n;
        }
        break;
    }
    }
    return r;
}

vector<int> excludedTaxa(const Report& frequencies, double cutoff) {
    vector<int> excluded;
    for (size_t i = 0; i < frequencies.rows.size(); ++i)
        if (frequencies.rows[i].at(8) >= cutoff) excluded.push_back(static_cast<int>(i));
    return excluded;
}

void display(const Report& r, const Parse& data, const string& input) {
    const bool skew = r.metric == Metric::Skew;
    const string labels = skew ? "AT / GC / AG / CT" : "A / G / C / T / GC / AT / R / Y / GAP";
    switch (r.metric) {
    case Metric::C:
        cout << "\n***** Organism-to Organism C Factor *****\n\nFile: " << input
             << "\nEx) 1~30 taxon -> C Factor between taxon 1 and other taxon\n\n";
        writeRows(cout, r, data);
        cout << "\nNA: fewer than two pairs with Tv > 0 or constant p-distance.\n";
        break;
    case Metric::Skew:
    case Metric::Frequencies:
        cout << "\n>> " << (skew ? "Skew Value" : "Nucleotide Frequecies") << ": " << labels << '\n';
        writeRows(cout, r, data);
        cout << "\n>> Mean: " << labels << '\n';
        writeValues(cout, r.summary);
        cout << (skew ? "NA: no bases for this skew." : "NA: no canonical DNA bases.")
             << " Means omit undefined entries.\n\n";
        break;
    case Metric::Rcfv:
        cout << "\n***** Taxon Specific RCFV Value *****\n\nFile: " << input << "\n\n";
        writeRows(cout, r, data);
        cout << "\nTotal: RCFV " << number(r.summary.front(), 6) << "\n\n";
        if (!isfinite(r.summary.front())) cout << "NA: a taxon has no canonical DNA bases.\n";
        break;
    case Metric::Missing:
        if (data.ids.size() == 1) cout << "NA: no other taxon for the mean.\n";
        cout << "\n***** Shared Missing Data *****\n\nFile: " << input
             << "\nEx) Organism-to-Organism Negative Overlap Missing Data"
                "\nEx) Column and Row of 2D Vector for Taxa\n\n";
        writeRows(cout, r, data);
        cout << "\n>> Mean: Taxon-Specific Missing Data\n";
        for (size_t i = 0; i < data.ids.size(); ++i)
            cout << data.ids[i] << ' ' << number(r.summary[i]) << '\n';
        cout << "\n>> Mean (" << input << "): " << number(r.summary.back()) << "\n\n";
        break;
    }
}

void saveNew(const string& path, const string& contents) {
    // Exclusive creation prevents appending to or replacing another run.
    FILE* file = fopen(path.c_str(), "wbx");
    if (!file) throw runtime_error("Cannot create new output: " + path);
    const auto written = fwrite(contents.data(), 1, contents.size(), file);
    if (fclose(file) != 0 || written != contents.size())
        throw runtime_error("Incomplete output: " + path);
}

void saveText(const Report& r, const Parse& data, const string& directory) {
    static const array<string, 5> names = {{"CValue.txt", "SKEW.txt", "Base_Frequencies.txt",
                                           "RCFV.txt", "Shared_Missing.txt"}};
    ostringstream out;
    writeRows(out, r, data);
    if (r.metric == Metric::Skew) out << '\n';
    saveNew(directory + names.at(static_cast<size_t>(r.metric) - 1), out.str());
}

namespace {
string field(const string& text) {
    string escaped;
    for (char ch : text) {
        switch (ch) {
        case '\\': escaped += "\\\\"; break;
        case '\t': escaped += "\\t"; break;
        case '\n': escaped += "\\n"; break;
        case '\r': escaped += "\\r"; break;
        default: escaped += ch;
        }
    }
    return escaped;
}
}

void writeTsv(ostream& out, const Report& r, const Parse& data, const string& input, double cutoff, Calvalue& cal) {
    const size_t n = data.ids.size(), length = data.sequences.front().size();
    ostringstream metadata;
    metadata << "1.0-p2\t" << field(input) << '\t';
    if (cutoff < 0) metadata << "none";
    else metadata << setprecision(17) << cutoff;
    metadata << '\t' << n << '\t' << length << '\t';
    const string prefix = metadata.str();
    auto emit = [&](const string& key, const string& taxon, const string& partner,
                    const string& denominator, double value) {
        out << prefix << key << '\t' << field(taxon) << '\t' << field(partner)
            << '\t' << denominator << '\t';
        if (isfinite(value)) out << setprecision(17) << value;
        else out << "NA";
        out << '\n';
    };

    const vector<string> labels = r.metric == Metric::Skew
        ? vector<string>{"AT_skew", "GC_skew", "AG_skew", "CT_skew"}
        : vector<string>{"A", "G", "C", "T", "GC", "AT", "R", "Y", "GAP"};
    vector<size_t> defined(labels.size(), 0);
    for (size_t i = 0; i < n; ++i) {
        const auto& id = data.ids[i];
        const auto& row = r.rows[i];
        if (r.metric == Metric::C) {
            emit("C_factor", id, "", "SD(p);Tv>0;pairwise_ACGT", row.front());
        } else if (r.metric == Metric::Rcfv) {
            emit("tsRCFV", id, "", to_string(n), row.front());
        } else if (r.metric == Metric::Missing) {
            for (size_t j = 0; j < n; ++j)
                emit("shared", id, data.ids[j], to_string(length), r.shared(i, j));
            emit("shared_mean", id, "", to_string(n - 1), r.summary[i]);
        } else {
            const auto& c = cal.baseCounts()[i];
            const array<size_t, 4> skewCounts = {{c[0]+c[3], c[1]+c[2], c[0]+c[1], c[2]+c[3]}};
            for (size_t k = 0; k < row.size(); ++k) {
                const size_t count = r.metric == Metric::Skew ? skewCounts[k]
                    : (k == 8 ? length : length - c[4]);
                emit(labels[k], id, "", to_string(count), row[k]);
                if (isfinite(row[k])) ++defined[k];
            }
        }
    }
    if (r.metric == Metric::Rcfv) emit("RCFV", "", "", "sum(tsRCFV)", r.summary.front());
    if (r.metric == Metric::Missing) emit("shared_overall", "", "", to_string(n), r.summary.back());
    if (r.metric == Metric::Skew || r.metric == Metric::Frequencies)
        for (size_t k = 0; k < labels.size(); ++k)
            emit(labels[k] + "_mean", "", "", to_string(defined[k]), r.summary[k]);
}
