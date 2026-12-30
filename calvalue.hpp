#ifndef cvalue_hpp
#define cvalue_hpp

#include <array>
#include <cstddef>
#include <string>
#include <vector>

using Matrix = std::vector<std::vector<double>>;
using BaseCounts = std::array<std::size_t, 5>;

// One instance per immutable alignment, shared by the requested metrics.
class Calvalue {
public:
    explicit Calvalue(const std::vector<std::string>& sequences) : rows(sequences) {}
    Calvalue(std::vector<std::string>&&) = delete;

    const std::vector<BaseCounts>& baseCounts();
    Matrix v_skew();
    Matrix nuc_freq();
    std::vector<double> rcfv_value();

    // A null output skips that statistic. Missing values use the lower triangle.
    void pairwise(std::vector<double>* factors, Matrix* missing) const;

private:
    const std::vector<std::string>& rows;
    std::vector<BaseCounts> counts;
};

#endif
