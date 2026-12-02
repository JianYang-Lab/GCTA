#include "data/summary/AssociationSummary.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <type_traits>
#include <vector>

namespace {

bool check(bool condition, const char* message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected) {
    return std::abs(actual - expected) <= 1e-12 * std::max(1.0, std::abs(expected));
}

double expectedVp(double freq, double beta, double se, double sampleSize) {
    const double heterozygosity = 2.0 * freq * (1.0 - freq);
    return heterozygosity * sampleSize * se * se + heterozygosity * beta * beta * sampleSize / (sampleSize - 1.0);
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

    const AssociationSummary::Row& row = result.rows[0];
    if (!check(row.freq == 0.2 && row.beta == 1.0 && row.se == 0.5 &&
                   row.pval == 0.01 && row.sampleSize == 100.0,
               "matched row numeric fields differ")) return false;

    const std::vector<double> expectedVariance{
        expectedVp(0.2, 1.0, 0.5, 100.0),
        expectedVp(0.4, 2.0, 0.25, 200.0),
        expectedVp(0.3, -1.5, 0.5, 300.0),
    };
    const std::vector<double> expectedGc{4.0, 64.0, 9.0};
    if (!check(result.count == 3, "read count excluded an unmatched valid row") ||
        !check(result.phenotypicVariance.size() == 3 && result.GC.size() == 3,
               "Vp or GC vector excluded an unmatched valid row")) return false;
    for (std::size_t i = 0; i < 3; ++i) {
        if (!check(close(result.phenotypicVariance[i], expectedVariance[i]), "Vp arithmetic or membership differs") ||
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
           check(result.phenotypicVariance.empty() && result.GC.empty(), "a sentinel row contributed to Vp or GC");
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
           check(result.phenotypicVariance == std::vector<double>{0.0, 0.0},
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
                     withNewline.phenotypicVariance.size() == 1 && withNewline.GC.size() == 1,
                 "terminated final row was not parsed") &&
           check(withoutNewline.count == 0 && withoutNewline.rows.empty() &&
                     withoutNewline.phenotypicVariance.empty() && withoutNewline.GC.empty(),
                 "unterminated final row was not discarded");
}

bool testGcDisabled() {
    std::istringstream input("rs1 A C 0.2 1.0 0.5 0.01 100\n");
    const std::map<std::string, int> genotypeNameMap{{"rs1", 0}};
    const AssociationSummary::ParseResult result =
        AssociationSummary::parse(input, genotypeNameMap, false);
    return check(result.count == 1 && result.phenotypicVariance.size() == 1 && result.GC.empty(),
                 "disabled GC changed read count, Vp, or GC membership");
}

template <typename Scalar>
bool testStatisticsCase(const std::vector<AssociationSummary::Row>& rows,
                        const std::vector<int>& acceptedRows, bool GC, double GCVal) {
    std::vector<double> callbackInputs;
    const std::function<double(double)> pvalue = [&callbackInputs](double value) {
        callbackInputs.push_back(value);
        return 0.1 + 0.2 + 1e-6 * value;
    };
    const AssociationSummary::Statistics<Scalar> result =
        AssociationSummary::statistics<Scalar>(rows, acceptedRows, GC, GCVal, pvalue);

    const std::size_t expectedSize = acceptedRows.size();
    if (!check(static_cast<std::size_t>(result.freq.size()) == expectedSize &&
                   static_cast<std::size_t>(result.beta.size()) == expectedSize &&
                   static_cast<std::size_t>(result.se.size()) == expectedSize &&
                   static_cast<std::size_t>(result.pval.size()) == expectedSize &&
                   static_cast<std::size_t>(result.chisq.size()) == expectedSize &&
                   static_cast<std::size_t>(result.sampleSize.size()) == expectedSize,
               "statistics output size differs from the accepted row count") ||
        !check(callbackInputs.size() == expectedSize,
               "p-value callback call count differs from the accepted row count")) return false;

    for (std::size_t i = 0; i < expectedSize; ++i) {
        const AssociationSummary::Row& row = rows[acceptedRows[i]];
        const auto beta = static_cast<Scalar>(row.beta);
        const auto se = static_cast<Scalar>(row.se);
        const Scalar chi = beta / se;
        const Scalar chisq =
            static_cast<Scalar>(static_cast<double>(chi) * static_cast<double>(chi));
        const double callbackInput =
            GC ? static_cast<double>(chisq) / GCVal : static_cast<double>(chisq);
        const auto pval = static_cast<Scalar>(0.1 + 0.2 + 1e-6 * callbackInput);

        if (!check(result.freq[i] == static_cast<Scalar>(row.freq),
                   "statistics frequency differs") ||
            !check(result.beta[i] == beta, "statistics beta differs") ||
            !check(result.se[i] == se, "statistics standard error differs") ||
            !check(result.sampleSize[i] == static_cast<Scalar>(row.sampleSize),
                   "statistics sample size differs") ||
            !check(result.chisq[i] == chisq,
                   "statistics chi-square differs from the scalar-stage oracle") ||
            !check(callbackInputs[i] == callbackInput,
                   "p-value callback input differs") ||
            !check(result.pval[i] == pval,
                   "statistics p-value differs from the callback output")) return false;
    }
    return true;
}

template <typename Scalar>
bool testStatistics() {
    const std::vector<AssociationSummary::Row> rows{
        {"row0", "A", "C", 0.15, 0.30, 0.06, 0.40, 1000.0},
        {"row1", "C", "A", 0.35, 0.21, 0.07, 0.20, 2500.0},
        {"row2", "G", "T", 0.05, -1.20, 0.25, 0.90, 500.0},
        {"row3", "T", "G", 0.45, 0.12, 0.05, 0.01, 7500.0},
        {"row4", "A", "G", 0.25, -0.18, 0.06, 0.05, 3000.0},
    };
    const std::vector<int> acceptedRows{4, 1, 3};

    if (std::is_same<Scalar, float>::value) {
        bool distinguished = false;
        for (int index : acceptedRows) {
            const AssociationSummary::Row& row = rows[index];
            const auto beta = static_cast<Scalar>(row.beta);
            const auto se = static_cast<Scalar>(row.se);
            const Scalar chi = beta / se;
            const Scalar scalarStage =
                static_cast<Scalar>(static_cast<double>(chi) * static_cast<double>(chi));
            const auto doubleStage = static_cast<Scalar>(
                (static_cast<double>(beta) / static_cast<double>(se)) *
                (static_cast<double>(beta) / static_cast<double>(se)));
            if (scalarStage != doubleStage) distinguished = true;
        }
        if (!check(distinguished,
                   "float test rows do not distinguish scalar-stage from double-stage evaluation"))
            return false;
    }

    if (!testStatisticsCase<Scalar>(rows, acceptedRows, false, -1.0) ||
        !testStatisticsCase<Scalar>(rows, acceptedRows, true, 1.1)) return false;

    bool callbackCalled = false;
    const AssociationSummary::Statistics<Scalar> empty =
        AssociationSummary::statistics<Scalar>(
            rows, {}, false, 1.0,
            [&callbackCalled](double) {
                callbackCalled = true;
                return 0.0;
            });
    return check(empty.freq.size() == 0 && empty.beta.size() == 0 &&
                     empty.se.size() == 0 && empty.pval.size() == 0 &&
                     empty.chisq.size() == 0 && empty.sampleSize.size() == 0,
                 "empty selection produced non-empty statistics") &&
           check(!callbackCalled, "empty selection invoked the p-value callback");
}

bool testFrequencyMatching() {
    const std::vector<AssociationSummary::Row> rows{
        {"accepted-direct", "A", "C", 0.25},
        {"rejected-direct", "G", "T", 0.25},
        {"accepted-flip", "C", "A", 0.75},
        {"rejected-flip", "T", "G", 0.25},
    };
    const std::vector<int> include{2, 0, 3, 1};
    const std::vector<std::string> snpNames{
        "accepted-direct", "rejected-direct", "accepted-flip", "rejected-flip"};
    const std::vector<std::string> allele1{"A", "G", "A", "G"};
    const std::vector<std::string> allele2{"C", "T", "C", "T"};
    std::vector<std::string> refA(4);
    std::vector<std::string> otherA(4);
    std::vector<double> mu{0.5, 1.0, 0.5, 0.5};

    const AssociationSummary::FrequencyMatchResult result = AssociationSummary::matchFrequencies(
        rows, include, snpNames, allele1, allele2, refA, otherA, mu, 0.05);

    if (!check(result.acceptedNames == std::vector<std::string>{"accepted-flip", "accepted-direct"},
               "accepted names did not follow include order") ||
        !check(result.acceptedRows == std::vector<int>{2, 0},
               "accepted source-row indices differ") ||
        !check(result.mismatches.size() == 2, "frequency mismatch count differs")) return false;

    const AssociationSummary::FrequencyMismatch& rejectedFlip = result.mismatches[0];
    const AssociationSummary::FrequencyMismatch& rejectedDirect = result.mismatches[1];
    if (!check(rejectedFlip.SNP == "rejected-flip" &&
                   rejectedFlip.summary_A1 == "T" && rejectedFlip.summary_A2 == "G" &&
                   rejectedFlip.summary_A1_freq == 0.25 &&
                   rejectedFlip.geno_A1 == "G" && rejectedFlip.geno_A2 == "T" &&
                   rejectedFlip.geno_A1_freq == 0.25,
               "rejected flip record or original genotype frequency differs") ||
        !check(rejectedDirect.SNP == "rejected-direct" &&
                   rejectedDirect.summary_A1 == "G" && rejectedDirect.summary_A2 == "T" &&
                   rejectedDirect.summary_A1_freq == 0.25 &&
                   rejectedDirect.geno_A1 == "G" && rejectedDirect.geno_A2 == "T" &&
                   rejectedDirect.geno_A1_freq == 0.5,
               "rejected nonflip record differs")) return false;

    return check(refA == std::vector<std::string>{"A", "G", "C", "T"},
                 "refA mutations differ") &&
           check(otherA == std::vector<std::string>{"C", "T", "A", "G"},
                 "otherA mutations differ") &&
           check(mu == std::vector<double>{0.5, 1.0, 1.5, 1.5},
                 "mu flip mutations differ");
}

bool testFrequencyMatchingUsesFirstDuplicateRow() {
    const std::vector<AssociationSummary::Row> rows{
        {"duplicate", "A", "C", 0.25},
        {"duplicate", "C", "A", 0.5},
    };
    const std::vector<int> include{0};
    const std::vector<std::string> snpNames{"duplicate"};
    const std::vector<std::string> allele1{"A"};
    const std::vector<std::string> allele2{"C"};
    std::vector<std::string> refA(1);
    std::vector<std::string> otherA(1);
    std::vector<double> mu{0.5};

    const AssociationSummary::FrequencyMatchResult result = AssociationSummary::matchFrequencies(
        rows, include, snpNames, allele1, allele2, refA, otherA, mu, 0.05);
    return check(result.acceptedNames == std::vector<std::string>{"duplicate"} &&
                     result.acceptedRows == std::vector<int>{0} && result.mismatches.empty(),
                 "duplicate summary ID did not select the first row") &&
           check(refA == std::vector<std::string>{"A"} &&
                     otherA == std::vector<std::string>{"C"} && mu == std::vector<double>{0.5},
                 "duplicate summary ID changed allele or mu mutations");
}

bool testFrequencyMatchingRejectsThresholdEquality() {
    const std::vector<AssociationSummary::Row> rows{{"threshold", "A", "C", 0.25}};
    const std::vector<int> include{0};
    const std::vector<std::string> snpNames{"threshold"};
    const std::vector<std::string> allele1{"A"};
    const std::vector<std::string> allele2{"C"};
    std::vector<std::string> refA(1);
    std::vector<std::string> otherA(1);
    std::vector<double> mu{1.0};

    const AssociationSummary::FrequencyMatchResult result = AssociationSummary::matchFrequencies(
        rows, include, snpNames, allele1, allele2, refA, otherA, mu, 0.25);
    return check(result.acceptedNames.empty() && result.acceptedRows.empty() &&
                     result.mismatches.size() == 1,
                 "frequency difference equal to the threshold was accepted") &&
           check(result.mismatches[0].SNP == "threshold" &&
                     result.mismatches[0].summary_A1_freq == 0.25 &&
                     result.mismatches[0].geno_A1_freq == 0.5 &&
                     refA == std::vector<std::string>{"A"} &&
                     otherA == std::vector<std::string>{"C"} && mu == std::vector<double>{1.0},
                 "threshold rejection fields or mutations differ");
}

bool testAlleleFiltering() {
    const std::vector<AssociationSummary::Row> rows{
        {"rsB", "C", "A", 0.20, 0.21, 0.07, 0.03, 2000.0},
        {"rsC", "A", "C", 0.40, 0.31, 0.08, 0.04, 3000.0},
        {"rsA", "A", "C", 0.10, 0.41, 0.09, 0.05, 4000.0},
        {"rsC", "T", "G", 0.35, 0.51, 0.10, 0.06, 5000.0},
        {"rsB", "G", "A", 0.25, 0.61, 0.11, 0.07, 6000.0},
        {"rsA", "C", "A", 0.15, 0.71, 0.12, 0.08, 7000.0},
        {"rsC", "G", "T", 0.45, 0.81, 0.13, 0.09, 8000.0},
        {"rsB", "A", "G", 0.30, 0.91, 0.14, 0.10, 9000.0},
        {"rsA", "G", "T", 0.50, 1.01, 0.15, 0.11, 10000.0},
    };
    const std::map<std::string, int> genotypeNameMap{{"rsA", 2}, {"rsB", 9}, {"rsC", 5}};
    std::vector<std::string> snpNames(10);
    std::vector<std::string> allele1(10);
    std::vector<std::string> allele2(10);
    snpNames[2] = "rsA";
    allele1[2] = "A";
    allele2[2] = "C";
    snpNames[5] = "rsC";
    allele1[5] = "G";
    allele2[5] = "T";
    snpNames[9] = "rsB";
    allele1[9] = "A";
    allele2[9] = "G";

    const AssociationSummary::AlleleFilterResult result = AssociationSummary::filterAlleles(
        rows, genotypeNameMap, snpNames, allele1, allele2);

    const std::vector<std::string> expectedNames{"rsA", "rsC", "rsB", "rsA", "rsC", "rsB"};
    if (!check(result.acceptedNames == expectedNames,
               "accepted names did not follow input order or lost duplicates") ||
        !check(result.rows.size() == expectedNames.size(),
               "accepted row count differs from accepted name count")) return false;

    for (std::size_t i = 0; i < expectedNames.size(); ++i) {
        const AssociationSummary::Row& source = rows[i + 2];
        const AssociationSummary::Row& accepted = result.rows[i];
        if (!check(accepted.SNP == source.SNP && accepted.A1 == source.A1 &&
                       accepted.A2 == source.A2 && accepted.freq == source.freq &&
                       accepted.beta == source.beta && accepted.se == source.se &&
                       accepted.pval == source.pval && accepted.sampleSize == source.sampleSize,
                   "accepted row did not preserve the full source row")) return false;
    }

    if (!check(result.mismatches.size() == 3, "allele mismatch count differs")) return false;
    const AssociationSummary::AlleleMismatch& first = result.mismatches[0];
    const AssociationSummary::AlleleMismatch& second = result.mismatches[1];
    const AssociationSummary::AlleleMismatch& third = result.mismatches[2];
    return check(first.SNP == "rsB" && first.A1 == "A" && first.A2 == "G" && first.RefA == "C",
                 "first mismatch record or input order differs") &&
           check(second.SNP == "rsC" && second.A1 == "G" && second.A2 == "T" && second.RefA == "A",
                 "second mismatch record or input order differs") &&
           check(third.SNP == "rsA" && third.A1 == "A" && third.A2 == "C" && third.RefA == "G",
                 "third mismatch record or input order differs");
}

bool testAlleleFilteringEmptyInput() {
    const AssociationSummary::AlleleFilterResult result =
        AssociationSummary::filterAlleles({}, {}, {}, {}, {});
    return check(result.rows.empty() && result.acceptedNames.empty() &&
                     result.mismatches.empty(),
                 "empty allele filtering input produced records");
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

} // namespace

int main() {
    const bool passed = testMatchedRowsAndStatistics() &&
                        testSkipSentinels() &&
                        testFrequencyUsesAtofWithoutSentinelSkip() &&
                        testFinalNewlineControlsLastRow() &&
                        testGcDisabled() &&
                        testStatistics<float>() &&
                        testStatistics<double>() &&
                        testFrequencyMatching() &&
                        testFrequencyMatchingUsesFirstDuplicateRow() &&
                        testFrequencyMatchingRejectsThresholdEquality() &&
                        testAlleleFiltering() &&
                        testAlleleFilteringEmptyInput() &&
                        testAlleleMismatchWriter() &&
                        testFrequencyMismatchWriter();
    if (!passed) return 1;
    std::cout << "AssociationSummary tests passed" << std::endl;
    return 0;
}
