#include "data/summary/AssociationSummary.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

bool check(bool condition, const char *message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected) {
    return std::abs(actual - expected) <= 1e-12 * std::max(1.0, std::abs(expected));
}

double expectedVp(double freq, double beta, double se, double N) {
    const double h = 2.0 * freq * (1.0 - freq);
    return h * N * se * se + h * beta * beta * N / (N - 1.0);
}

bool testMatchedRowsAndStatistics() {
    std::istringstream input(
        "rs2 c t 0.2 1.0 0.5 0.01 100\n"
        "outside a g 0.4 2.0 0.25 0.02 200\n"
        "rs1 g a 0.3 -1.5 0.5 0.03 300\n");
    const std::map<std::string, int> genotypeNameMap{{"rs1", 4}, {"rs2", 7}};
    const AssociationSummary::ParseResult result =
        AssociationSummary::parse(input, genotypeNameMap, true);

    if (!check(result.rows.size() == 2, "matched row count differs") ||
        !check(result.rows[0].SNP == "rs2" && result.rows[1].SNP == "rs1",
               "matched rows did not retain input order") ||
        !check(result.rows[0].A1 == "C" && result.rows[0].A2 == "T" &&
                   result.rows[1].A1 == "G" && result.rows[1].A2 == "A",
               "alleles were not uppercased")) return false;

    const AssociationSummary::Row &row = result.rows[0];
    if (!check(row.freq == 0.2 && row.beta == 1.0 && row.se == 0.5 &&
                   row.p == 0.01 && row.N == 100.0,
               "matched row numeric fields differ")) return false;

    const std::vector<double> expectedVariance{
        expectedVp(0.2, 1.0, 0.5, 100.0),
        expectedVp(0.4, 2.0, 0.25, 200.0),
        expectedVp(0.3, -1.5, 0.5, 300.0),
    };
    const std::vector<double> expectedGc{4.0, 64.0, 9.0};
    if (!check(result.count == 3, "read count excluded an unmatched valid row") ||
        !check(result.Vp.size() == 3 && result.GC.size() == 3,
               "Vp or GC vector excluded an unmatched valid row")) return false;
    for (std::size_t i = 0; i < 3; ++i) {
        if (!check(close(result.Vp[i], expectedVariance[i]), "Vp arithmetic or membership differs") ||
            !check(close(result.GC[i], expectedGc[i]), "GC arithmetic or membership differs")) return false;
    }
    return true;
}

bool testSkipSentinels() {
    std::istringstream input(
        "beta_na A C 0.2 NA 0.5 0.01 100\n"
        "beta_dot A C 0.2 . 0.5 0.01 100\n"
        "se_na A C 0.2 1.0 NA 0.01 100\n"
        "se_dot A C 0.2 1.0 . 0.01 100\n"
        "se_zero A C 0.2 1.0 0 0.01 100\n"
        "p_na A C 0.2 1.0 0.5 NA 100\n"
        "p_dot A C 0.2 1.0 0.5 . 100\n"
        "n_na A C 0.2 1.0 0.5 0.01 NA\n"
        "n_dot A C 0.2 1.0 0.5 0.01 .\n");
    const std::map<std::string, int> genotypeNameMap;
    const AssociationSummary::ParseResult result =
        AssociationSummary::parse(input, genotypeNameMap, true);
    return check(result.rows.empty(), "a sentinel row was returned") &&
        check(result.count == 0, "a sentinel row contributed to the read count") &&
        check(result.Vp.empty() && result.GC.empty(), "a sentinel row contributed to Vp or GC");
}

bool testFrequencyUsesAtofWithoutSentinelSkip() {
    std::istringstream input(
        "freq_na a c NA 1.0 0.5 0.01 100\n"
        "freq_dot a c . 1.0 0.5 0.01 100\n");
    const std::map<std::string, int> genotypeNameMap{{"freq_na", 0}, {"freq_dot", 1}};
    const AssociationSummary::ParseResult result =
        AssociationSummary::parse(input, genotypeNameMap, true);
    return check(result.count == 2 && result.rows.size() == 2,
                 "frequency NA or dot incorrectly skipped a row") &&
        check(result.rows[0].freq == 0.0 && result.rows[1].freq == 0.0,
              "frequency did not use atof for NA and dot") &&
        check(result.Vp == std::vector<double>{0.0, 0.0},
              "zero frequency did not produce zero Vp") &&
        check(result.GC == std::vector<double>{4.0, 4.0},
              "frequency sentinel changed GC membership or arithmetic");
}

bool testFinalNewlineControlsLastRow() {
    const std::string row = "rs1 a c 0.2 1.0 0.5 0.01 100";
    const std::map<std::string, int> genotypeNameMap{{"rs1", 0}};
    std::istringstream terminated(row + "\n");
    const AssociationSummary::ParseResult withNewline =
        AssociationSummary::parse(terminated, genotypeNameMap, true);
    std::istringstream unterminated(row);
    const AssociationSummary::ParseResult withoutNewline =
        AssociationSummary::parse(unterminated, genotypeNameMap, true);

    return check(withNewline.count == 1 && withNewline.rows.size() == 1 &&
                     withNewline.Vp.size() == 1 && withNewline.GC.size() == 1,
                 "terminated final row was not parsed") &&
        check(withoutNewline.count == 0 && withoutNewline.rows.empty() &&
                  withoutNewline.Vp.empty() && withoutNewline.GC.empty(),
              "unterminated final row was not discarded");
}

bool testGcDisabled() {
    std::istringstream input("rs1 A C 0.2 1.0 0.5 0.01 100\n");
    const std::map<std::string, int> genotypeNameMap{{"rs1", 0}};
    const AssociationSummary::ParseResult result =
        AssociationSummary::parse(input, genotypeNameMap, false);
    return check(result.count == 1 && result.Vp.size() == 1 && result.GC.empty(),
                 "disabled GC changed read count, Vp, or GC membership");
}

bool testAlleleMismatchWriter() {
    std::ostringstream emptyOutput;
    AssociationSummary::writeAlleleMismatches(emptyOutput, {});
    if (!check(emptyOutput.str() == "SNP\tA1\tA2\tRefA\n",
               "empty allele mismatch output header differs")) return false;

    const std::vector<AssociationSummary::AlleleMismatch> records{
        {"rs2", "A", "G", "T"},
        {"rs1", "C", "T", "G"},
    };
    std::ostringstream output;
    AssociationSummary::writeAlleleMismatches(output, records);
    return check(output.str() ==
                     "SNP\tA1\tA2\tRefA\n"
                     "rs2\tA\tG\tT\n"
                     "rs1\tC\tT\tG\n",
                 "allele mismatch bytes or record order differ");
}

bool testFrequencyMismatchWriter() {
    std::ostringstream emptyOutput;
    AssociationSummary::writeFrequencyMismatches(emptyOutput, {});
    if (!check(emptyOutput.str() ==
                   "SNP\tsummary_A1\tsummary_A2\tsummary_A1_freq\tgeno_A1\tgeno_A2\tgeno_A1_freq\n",
               "empty frequency mismatch output header differs")) return false;

    const std::vector<AssociationSummary::FrequencyMismatch> records{
        {"rs2", "A", "G", 0.123456789, "C", "T", 0.0000001},
        {"rs1", "C", "T", 0.25, "A", "G", 0.75},
    };
    std::ostringstream output;
    AssociationSummary::writeFrequencyMismatches(output, records);
    return check(output.str() ==
                     "SNP\tsummary_A1\tsummary_A2\tsummary_A1_freq\tgeno_A1\tgeno_A2\tgeno_A1_freq\n"
                     "rs2\tA\tG\t0.123457\tC\tT\t1e-07\n"
                     "rs1\tC\tT\t0.25\tA\tG\t0.75\n",
                 "frequency mismatch bytes, numeric formatting, or record order differ");
}

}

int main() {
    const bool passed = testMatchedRowsAndStatistics() &&
        testSkipSentinels() &&
        testFrequencyUsesAtofWithoutSentinelSkip() &&
        testFinalNewlineControlsLastRow() &&
        testGcDisabled() &&
        testAlleleMismatchWriter() &&
        testFrequencyMismatchWriter();
    if (!passed) return 1;
    std::cout << "AssociationSummary parser and writer tests passed" << std::endl;
    return 0;
}
