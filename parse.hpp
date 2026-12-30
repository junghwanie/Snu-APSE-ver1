#ifndef parse_hpp
#define parse_hpp

#include <string>
#include <vector>

class Parse {
public:
    explicit Parse(const std::string& path);
    std::vector<std::string> ids;
    std::vector<std::string> sequences;

    std::vector<std::string> retainedFasta(const std::vector<int>& excluded) const;
};

#endif
