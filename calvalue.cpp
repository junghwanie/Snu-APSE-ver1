#include "calvalue.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

using namespace std;

namespace {
const double unavailable = numeric_limits<double>::quiet_NaN();

// Adjacent codes form the purine and pyrimidine groups. Only N/N and -/-
const array<unsigned char, 256> code = [] {
    array<unsigned char, 256> table;
    table.fill(6);
    table['A'] = 0;
    table['G'] = 1;
    table['C'] = 2;
    table['T'] = 3;
    table['N'] = 4;
    table['-'] = 5;
    return table;
}();

struct Pair {
    double ratio, distance;
};

template<bool NeedC, bool NeedMissing>
Pair compareRows(const string& a, const string& b, double* shared) {
    size_t valid = 0, ti = 0, tv = 0, both = 0;
    for (size_t k = 0; k < a.size(); ++k) {
        const unsigned x = code[static_cast<unsigned char>(a[k])];
        const unsigned y = code[static_cast<unsigned char>(b[k])];
        if (NeedMissing) both += (x == y) & ((x == 4) | (x == 5));
        if (NeedC) {
            const bool usable = (x < 4) & (y < 4);
            valid += usable;
            ti += usable & ((x ^ y) == 1);
            tv += usable & ((x ^ y) >= 2);
        }
    }
    if (NeedMissing) *shared = double(both) / a.size();
    if (!NeedC || !tv) return {0, -1};
    return {double(ti) / tv, double(ti + tv) / valid};
}

struct Moments {
    size_t count = 0;
    double ratio = 0, distance = 0, minDistance = 1, maxDistance = 0;
    double ratioSS = 0, distanceSS = 0;

    void add(Pair p) {
        ++count;
        ratio += p.ratio;
        distance += p.distance;
        minDistance = min(minDistance, p.distance);
        maxDistance = max(maxDistance, p.distance);
    }

    void center(Pair p) {
        const double dr = p.ratio - ratio, dp = p.distance - distance;
        ratioSS += dr * dr;
        distanceSS += dp * dp;
    }
};

double skew(size_t x, size_t y) {
    return x + y ? (double(x) - double(y)) / (x + y) : unavailable;
}
}

void Calvalue::pairwise(vector<double>* factors, Matrix* missing) const {
    const size_t n = rows.size();
    if (!factors && !missing) return;
    if (missing) {
        missing->resize(n);
        for (size_t i = 0; i < n; ++i) {
            (*missing)[i].resize(i + 1);
            size_t diagonal = 0;
            for (char b : rows[i]) diagonal += b == '-' || b == 'N';
            (*missing)[i][i] = double(diagonal) / rows[i].size();
        }
    }

    // Keep at most 64 KiB of pair values for the centered variance pass.
    // Larger alignments recompute them to retain P1 rounding with O(n) C storage.
    const size_t maxPairs = 65536 / sizeof(Pair);
    const bool cache = factors && n > 1 && n <= (2 * maxPairs) / (n - 1);
    vector<Pair> pairs;
    if (cache) pairs.reserve(n * (n - 1) / 2);
    vector<Moments> stats(factors ? n : 0);

    // Updating both rows in this order visits each taxon's partners in ID order.
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            if (!factors) {
                compareRows<false, true>(rows[i], rows[j], &(*missing)[j][i]);
                continue;
            }
            const Pair p = missing
                ? compareRows<true, true>(rows[i], rows[j], &(*missing)[j][i])
                : compareRows<true, false>(rows[i], rows[j], nullptr);
            if (cache) pairs.push_back(p);
            if (p.distance < 0) continue;
            stats[i].add(p);
            stats[j].add(p);
        }
    }
    if (!factors) return;
    for (auto& s : stats) {
        if (!s.count) continue;
        s.ratio /= s.count;
        s.distance /= s.count;
    }
    size_t index = 0;
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            const Pair p = cache ? pairs[index++] :
                compareRows<true, false>(rows[i], rows[j], nullptr);
            if (p.distance < 0) continue;
            stats[i].center(p);
            stats[j].center(p);
        }
    }
    factors->assign(n, unavailable);
    for (size_t i = 0; i < n; ++i) {
        const auto& s = stats[i];
        if (s.count >= 2 && s.minDistance != s.maxDistance)
            (*factors)[i] = sqrt(s.ratioSS / s.distanceSS);
    }
}

const vector<BaseCounts>& Calvalue::baseCounts() {
    if (counts.empty()) {
        counts.resize(rows.size(), BaseCounts{});
        for (size_t i = 0; i < rows.size(); ++i)
            for (unsigned char b : rows[i])
                ++counts[i][min<unsigned>(code[b], 4)];
    }
    return counts;
}

Matrix Calvalue::v_skew() {
    Matrix result;
    result.reserve(rows.size());
    for (const auto& row : baseCounts()) {
        const size_t a = row[0], g = row[1], c = row[2], t = row[3];
        result.push_back({skew(a,t), skew(g,c), skew(a,g), skew(c,t)});
    }
    return result;
}

Matrix Calvalue::nuc_freq() {
    Matrix result;
    result.reserve(rows.size());
    for (const auto& row : baseCounts()) {
        const double a = row[0], g = row[1], c = row[2], t = row[3];
        const double valid = a + g + c + t;
        if (valid > 0)
            result.push_back({a/valid, g/valid, c/valid, t/valid, (g+c)/valid,
                              (a+t)/valid, (a+g)/valid, (c+t)/valid, row[4]/(valid+row[4])});
        else {
            result.emplace_back(9, unavailable);
            result.back()[8] = 1;
        }
    }
    return result;
}

vector<double> Calvalue::rcfv_value() {
    const auto& bases = baseCounts();
    const size_t n = bases.size();
    array<double, 4> means{};
    for (const auto& row : bases) {
        const double valid = rows.front().size() - row[4];
        if (!valid) return vector<double>(n, unavailable);
        for (size_t b = 0; b < 4; ++b) means[b] += row[b] / valid;
    }
    for (double& mean : means) mean /= n;
    vector<double> contributions(n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        const double valid = rows.front().size() - bases[i][4];
        for (size_t b = 0; b < 4; ++b)
            contributions[i] += fabs(bases[i][b] / valid - means[b]);
        contributions[i] /= n;
    }
    return contributions;
}
