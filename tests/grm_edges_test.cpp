#include "data/individual/GenotypeData.h"

#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

class TestGenotypeData : public GenotypeData {
  public:
    TestGenotypeData() : GenotypeData(22, 0.9, "grm_edge_test") {
    }
    using GenotypeData::fid_;
    using GenotypeData::id_map_;
    using GenotypeData::indi_num_;
    using GenotypeData::keep_;
    using GenotypeData::pid_;
    using GenotypeData::read_grm_id;
    using GenotypeData::sex_;
};

bool test_read_grm_identifier() {
    const std::filesystem::path directory =
        std::filesystem::temp_directory_path() / "gcta_grm_edge_identifiers";
    std::filesystem::create_directories(directory);
    const std::filesystem::path prefix = directory / "matrix";
    {
        std::ofstream identifier(prefix.string() + ".grm.id");
        identifier << "F1\tI1\nF2\tI2\nF3\tI3\n";
    }

    TestGenotypeData data;
    std::vector<std::string> identifiers;
    const int count = data.read_grm_id(prefix.string(), identifiers, false, true);

    bool passed = check(count == 3, "GRM identifier count differs") &&
                  check(identifiers == std::vector<std::string>{"F1:I1", "F2:I2", "F3:I3"},
                        "GRM identifiers differ") &&
                  check(data.indi_num_ == 3, "GRM individual count differs") &&
                  check(data.fid_ == std::vector<std::string>{"F1", "F2", "F3"}, "GRM family identifiers differ") &&
                  check(data.pid_ == std::vector<std::string>{"I1", "I2", "I3"}, "GRM individual identifiers differ") &&
                  check(data.keep_ == std::vector<int>{0, 1, 2}, "GRM keep order differs") &&
                  check(data.sex_.size() == 3, "GRM sex vector size differs") &&
                  check(data.id_map_.size() == 3 && data.id_map_.at("F2:I2") == 1, "GRM identifier map differs");
    std::filesystem::remove_all(directory);
    return passed;
}

} // namespace

int main() {
    if (!test_read_grm_identifier()) return 1;
    std::cout << "GRM edge tests passed" << std::endl;
    return 0;
}
