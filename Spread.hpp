#ifndef Spread_hpp
#define Spread_hpp

#include "parse.hpp"
#include "calvalue.hpp"
#include <iosfwd>
#include <string>
#include <vector>

enum class Metric { C = 1, Skew, Frequencies, Rcfv, Missing };

struct Report {
    Metric metric;
    Matrix rows;
    std::vector<double> summary;

    double shared(std::size_t i, std::size_t j) const {
        return i >= j ? rows[i][j] : rows[j][i];
    }
};

Report calculate(Metric metric, Calvalue& cal, Matrix* shared = nullptr);
std::vector<int> excludedTaxa(const Report& frequencies, double cutoff);
void display(const Report& report, const Parse& data, const std::string& input);
void saveText(const Report& report, const Parse& data, const std::string& directory);
void saveNew(const std::string& path, const std::string& contents);
void writeTsv(std::ostream& out, const Report& report, const Parse& data,
              const std::string& input, double cutoff, Calvalue& cal);

#endif
