#include "analysis/MLMA.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <utility>
#include <vector>

namespace {

bool check(bool condition, const char *message) {
    if(condition) return true;
    std::cerr << message << std::endl;
    return false;
}

bool close(double actual, double expected, double tolerance) {
    return std::abs(actual - expected) < tolerance * std::max(1.0, std::abs(expected));
}

bool invert(int size, float *matrix) {
    Eigen::MatrixXf dense(size, size);
    for(int i = 0; i < size; i++) {
        for(int j = 0; j < size; j++) dense(i, j) = matrix[i * size + j];
    }
    dense = dense.inverse();
    for(int i = 0; i < size; i++) {
        for(int j = 0; j < size; j++) matrix[i * size + j] = dense(i, j);
    }
    return true;
}

bool testAssociationWriter() {
    std::ostringstream output;
    MLMA::writeAssociationHeader(output);
    if(!check(output.str() == "Chr\tSNP\tbp\tA1\tA2\tFreq\tb\tse\tp\n", "MLMA association header differs")) return false;

    const MLMA::AssociationRecord numeric{7, "rs7", 12345, "A", "G", 0.25, 1.5, 0.125, 0.05};
    output.str("");
    MLMA::writeAssociationRow(output, numeric);
    if(!check(output.str() == "7\trs7\t12345\tA\tG\t0.25\t1.5\t0.125\t0.05\n", "MLMA numeric association row differs")) return false;

    MLMA::AssociationRecord sentinel = numeric;
    sentinel.p = 2.0;
    output.str("");
    MLMA::writeAssociationRow(output, sentinel);
    if(!check(output.str() == "7\trs7\t12345\tA\tG\tNA\tNA\tNA\tNA\n", "MLMA association sentinel row differs")) return false;

    MLMA::AssociationRecord boundary = numeric;
    boundary.p = 1.5;
    output.str("");
    MLMA::writeAssociationRow(output, boundary);
    if(!check(output.str() == "7\trs7\t12345\tA\tG\t0.25\t1.5\t0.125\t1.5\n", "MLMA association p-value boundary differs")) return false;

    const MLMA::AssociationRecord fieldOrder{22, "rsOrder", 987654, "C", "T", 0.75, -3.5, 2.25, 0.0001};
    output.str("");
    MLMA::writeAssociationRow(output, fieldOrder);
    return check(output.str() == "22\trsOrder\t987654\tC\tT\t0.75\t-3.5\t2.25\t0.0001\n", "MLMA association field order differs");
}

bool testLocoChromosomes() {
    const std::vector<int> markerChromosomes{3, 1, 2, 1, 5, 2, 4, 3};
    const MLMA::LocoChromosomes mixed = MLMA::locoChromosomes(markerChromosomes, 3);
    if(!check(mixed.unique == std::vector<int>{1, 2, 3, 4, 5}, "MLMA LOCO chromosomes are not sorted unique") ||
       !check(mixed.autosomes == std::vector<int>{1, 2, 3}, "MLMA LOCO autosomes differ")) return false;

    const std::vector<int> twoUniqueMarkers{4, 9, 4};
    const MLMA::LocoChromosomes twoUnique = MLMA::locoChromosomes(twoUniqueMarkers, 4);
    if(!check(twoUnique.unique == std::vector<int>{4, 9}, "MLMA LOCO two-chromosome unique set differs") ||
       !check(twoUnique.autosomes == std::vector<int>{4}, "MLMA LOCO two-chromosome autosome set differs") ||
       !check(!(twoUnique.unique.size() < 2), "MLMA LOCO two-chromosome prefilter is satisfied")) return false;

    const MLMA::LocoChromosomes empty = MLMA::locoChromosomes(std::vector<int>(), 22);
    return check(empty.unique.empty(), "MLMA LOCO empty unique set differs") &&
        check(empty.autosomes.empty(), "MLMA LOCO empty autosome set differs");
}

bool testSampleMap() {
    const std::vector<std::string> familyIds{"f1", "f2", "f3", "f1", "f2"};
    const std::vector<std::string> individualIds{"i1", "i2", "i3", "i1", "i2"};
    const std::vector<int> keep{4, 2, 0, 3, 0};

    const MLMA::SampleMap sampleMap = MLMA::sampleMap(familyIds, individualIds, keep);

    const std::vector<std::string> expectedIds{"f2:i2", "f3:i3", "f1:i1", "f1:i1", "f1:i1"};
    if(!check(sampleMap.ids == expectedIds, "MLMA sample IDs differ")) return false;
    if(!check(sampleMap.indices.size() == 3, "MLMA sample index count differs")) return false;
    if(!check(sampleMap.indices.at("f2:i2") == 0 &&
              sampleMap.indices.at("f3:i3") == 1 &&
              sampleMap.indices.at("f1:i1") == 2,
              "MLMA sample index mapping differs")) return false;
    return check(sampleMap.indices.at("f1:i1") == 2, "MLMA duplicate sample did not keep the first index");
}

bool testVarianceNames() {
    const MLMA::VarianceNames none = MLMA::varianceNames(0);
    if(!check(none.variance == std::vector<std::string>{"V(e)"}, "MLMA zero-GRM variance names differ")) return false;
    if(!check(none.heritability.empty(), "MLMA zero-GRM heritability names differ")) return false;

    const MLMA::VarianceNames single = MLMA::varianceNames(1);
    if(!check(single.variance == std::vector<std::string>{"V(G)", "V(e)"},
              "MLMA single-GRM variance names differ")) return false;
    if(!check(single.heritability == std::vector<std::string>{"V(G)/Vp"},
              "MLMA single-GRM heritability names differ")) return false;

    const MLMA::VarianceNames multiple = MLMA::varianceNames(3);
    if(!check(multiple.variance == std::vector<std::string>{"V(G1)", "V(G2)", "V(G3)", "V(e)"},
              "MLMA multiple-GRM variance names differ")) return false;
    if(!check(multiple.heritability == std::vector<std::string>{"V(G1)/Vp", "V(G2)/Vp", "V(G3)/Vp"},
              "MLMA multiple-GRM heritability names differ")) return false;
    if(!check(multiple.variance.back() == "V(e)" && multiple.heritability.back() == "V(G3)/Vp",
              "MLMA variance-only terminal error name differs")) return false;

    // Legacy adapter: append to vectors that already hold names.
    std::vector<std::string> varName{"existing"};
    std::vector<std::string> hsqName{"existing"};
    const MLMA::VarianceNames appended = MLMA::varianceNames(2);
    varName.insert(varName.end(), appended.variance.begin(), appended.variance.end());
    hsqName.insert(hsqName.end(), appended.heritability.begin(), appended.heritability.end());
    return check(varName == std::vector<std::string>{"existing", "V(G1)", "V(G2)", "V(e)"},
                 "MLMA appended variance names differ") &&
        check(hsqName == std::vector<std::string>{"existing", "V(G1)/Vp", "V(G2)/Vp"},
              "MLMA appended heritability names differ");
}

template<typename Scalar>
bool testPhenotype() {
    const std::vector<std::string> phenotypeIds{"f3:i3", "absent", "f1:i1", "f2:i2", "f1:i1"};
    const std::vector<std::vector<std::string>> values{
        {"1.5", "3.5e2"},
        {"9.5", "99.5"},
        {"3.5", "4.5"},
        {"5.5", "-2.25"},
        {"7.5", "8.5"},
    };
    const std::map<std::string, int> sampleIndices{{"f2:i2", 0}, {"f3:i3", 1}, {"f1:i1", 2}};

    const MLMA::Vector<Scalar> second = MLMA::phenotype<Scalar>(phenotypeIds, values, 2, sampleIndices, 5);
    if(!check(second.size() == 5, "MLMA phenotype sample count differs") ||
       !check(second[1] == 350.0 && second[0] == -2.25 && second[2] == 8.5,
              "MLMA phenotype selected column or conversion differs") ||
       !check(second[3] == 0.0 && second[4] == 0.0, "MLMA phenotype untouched samples are not zero")) return false;

    const MLMA::Vector<Scalar> first = MLMA::phenotype<Scalar>(phenotypeIds, values, 1, sampleIndices, 5);
    return check(first[1] == 1.5 && first[0] == 5.5 && first[2] == 7.5,
                 "MLMA phenotype first column differs") &&
        check(first[3] == 0.0 && first[4] == 0.0, "MLMA phenotype first column untouched samples are not zero");
}

template<typename Scalar>
bool testAssociationPhenotype() {
    MLMA::Vector<Scalar> y(3);
    y << 1.5, -2.0, 0.25;
    MLMA::Matrix<Scalar> X(3, 2);
    X << 2.0, -1.0,
         0.5, 1.0,
         -1.5, 2.0;
    MLMA::Vector<Scalar> coefficients(2);
    coefficients << 0.25, -0.5;
    const MLMA::Vector<Scalar> yCopy = y;
    const MLMA::Matrix<Scalar> XCopy = X;
    const MLMA::Vector<Scalar> coefficientCopy = coefficients;

    const std::vector<float> adjusted = MLMA::associationPhenotype<Scalar>(y, X, coefficients, false);
    if(!check(adjusted.size() == 3, "MLMA association phenotype sample count differs") ||
       !check(adjusted[0] == 0.5f && adjusted[1] == -1.625f && adjusted[2] == 1.625f,
              "MLMA association phenotype covariate adjustment differs")) return false;

    // The mismatched coefficients make X * coefficients invalid, so this branch must not evaluate it.
    MLMA::Vector<Scalar> unreachable(4);
    unreachable << std::numeric_limits<Scalar>::infinity(), std::numeric_limits<Scalar>::infinity(),
        std::numeric_limits<Scalar>::infinity(), std::numeric_limits<Scalar>::infinity();
    const MLMA::Vector<Scalar> unreachableCopy = unreachable;
    const std::vector<float> unadjusted = MLMA::associationPhenotype<Scalar>(y, X, unreachable, true);
    if(!check(unadjusted.size() == 3, "MLMA unadjusted association phenotype sample count differs") ||
       !check(unadjusted[0] == 1.5f && unadjusted[1] == -2.0f && unadjusted[2] == 0.25f,
              "MLMA unadjusted association phenotype differs")) return false;

    return check((y.array() == yCopy.array()).all(), "MLMA association phenotype modified y") &&
        check((X.array() == XCopy.array()).all(), "MLMA association phenotype modified X") &&
        check((coefficients.array() == coefficientCopy.array()).all(),
              "MLMA association phenotype modified coefficients") &&
        check((unreachable.array() == unreachableCopy.array()).all(),
              "MLMA association phenotype modified unused coefficients");
}

template<typename Scalar>
bool testLocoGrm() {
    const std::vector<int> chrs{1, 2, 1, 3};
    std::vector<float> skipped(9, 20.0f);
    std::vector<float> chr2{
        1.0f, 1.0f, 2.0f,
        1.0f, 2.0f, 3.0f,
        2.0f, 3.0f, 4.0f,
    };
    std::vector<float> duplicate(9, 40.0f);
    std::vector<float> chr3{
        3.0f, 5.0f, 7.0f,
        5.0f, 5.0f, 11.0f,
        7.0f, 11.0f, 9.0f,
    };
    const std::vector<float *> grmChrs{skipped.data(), chr2.data(), duplicate.data(), chr3.data()};
    const std::vector<float> markerCount{2.0f, 4.0f, 8.0f, 12.0f};
    const std::vector<int> kp{2, 0, 1};

    const MLMA::Matrix<Scalar> actual = MLMA::makeLocoGrm<Scalar>(0, chrs, grmChrs, markerCount, kp, 3);
    MLMA::Matrix<Scalar> expected(3, 3);
    expected << 7.75f, 5.75f, 9.0f,
                5.75f, 2.5f, 4.0f,
                9.0f, 4.0f, 4.25f;
    for(int i = 0; i < 3; i++) {
        for(int j = 0; j < 3; j++) {
            if(!check(actual(i, j) == expected(i, j), "MLMA LOCO GRM differs")) return false;
        }
    }
    return true;
}

template<typename Scalar>
bool testCopyGrm() {
    MLMA::Matrix<Scalar> source(4, 4);
    source << 1.0, 2.0, 3.0, 4.0,
              5.0, 6.0, 7.0, 8.0,
              9.0, 10.0, 11.0, 12.0,
              13.0, 14.0, 15.0, 16.0;
    const std::vector<int> kp{2, 0, 3, 1};

    const MLMA::Matrix<Scalar> actual = MLMA::copyGrm(source, kp);

    MLMA::Matrix<Scalar> expected(4, 4);
    expected << 11.0, 3.0, 15.0, 7.0,
                3.0, 1.0, 13.0, 5.0,
                15.0, 13.0, 16.0, 8.0,
                7.0, 5.0, 8.0, 6.0;
    for(int i = 0; i < 4; i++) {
        for(int j = 0; j < 4; j++) {
            if(!check(actual(i, j) == expected(i, j), "MLMA copied GRM differs") ||
               !check(actual(i, j) == actual(j, i), "MLMA copied GRM is not symmetric")) return false;
        }
    }
    return true;
}

template<typename Scalar>
bool testCopyFlatGrm() {
    const float source[] = {
        1.0f, 2.0f, 3.0f, 4.0f,
        5.0f, 6.0f, 7.0f, 8.0f,
        9.0f, 10.0f, 11.0f, 12.0f,
        13.0f, 14.0f, 15.0f, 16.0f,
    };
    const std::vector<int> kp{2, 0, 3, 1};

    const MLMA::Matrix<Scalar> actual = MLMA::copyFlatGrm<Scalar>(source, 4, kp);

    MLMA::Matrix<Scalar> expected(4, 4);
    expected << 11.0, 3.0, 15.0, 7.0,
                3.0, 1.0, 13.0, 5.0,
                15.0, 13.0, 16.0, 8.0,
                7.0, 5.0, 8.0, 6.0;
    for(int i = 0; i < 4; i++) {
        for(int j = 0; j < 4; j++) {
            if(!check(actual(i, j) == expected(i, j), "MLMA copied flat GRM differs") ||
               !check(actual(i, j) == actual(j, i), "MLMA copied flat GRM is not symmetric")) return false;
        }
    }
    return true;
}

template<typename Scalar>
bool testAlignGrmValues() {
    MLMA::Matrix<Scalar> source(4, 4);
    source << 1.0, 2.0, 3.0, 4.0,
              5.0, 6.0, 7.0, 8.0,
              9.0, 10.0, 11.0, 12.0,
              13.0, 14.0, 15.0, 16.0;
    const std::vector<int> kp{2, 0, 3, 1};

    const MLMA::Matrix<Scalar> actual = MLMA::alignGrm(source, kp);

    MLMA::Matrix<Scalar> expected(4, 4);
    expected << 11.0, 9.0, 15.0, 10.0,
                 9.0, 1.0, 13.0, 5.0,
                 15.0, 13.0, 16.0, 14.0,
                 10.0, 5.0, 14.0, 6.0;
    for(int j = 0; j < 4; j++) {
        for(int k = 0; k < 4; k++) {
            if(!check(actual(j, k) == expected(j, k), "MLMA aligned relationship matrix differs") ||
               !check(actual(j, k) == actual(k, j), "MLMA aligned relationship matrix is not symmetric")) return false;
        }
    }
    return true;
}

template<typename Scalar>
bool testAlignGrm() {
    MLMA::Matrix<Scalar> source(4, 4);
    source << 1.0, 2.0, 3.0, 4.0,
              5.0, 6.0, 7.0, 8.0,
              9.0, 10.0, 11.0, 12.0,
              13.0, 14.0, 15.0, 16.0;
    Eigen::MatrixXf sourceN(4, 4);
    sourceN << 21.0f, 22.0f, 23.0f, 24.0f,
               25.0f, 26.0f, 27.0f, 28.0f,
               29.0f, 30.0f, 31.0f, 32.0f,
               33.0f, 34.0f, 35.0f, 36.0f;
    const std::vector<int> kp{2, 0, 3, 1};

    const MLMA::AlignedGrm<Scalar> actual = MLMA::alignGrm(source, sourceN, kp);

    MLMA::Matrix<Scalar> expectedValues(4, 4);
    expectedValues << 11.0, 9.0, 15.0, 10.0,
                      9.0, 1.0, 13.0, 5.0,
                      15.0, 13.0, 16.0, 14.0,
                      10.0, 5.0, 14.0, 6.0;
    Eigen::MatrixXf expectedCounts(4, 4);
    expectedCounts << 31.0f, 29.0f, 35.0f, 30.0f,
                      29.0f, 21.0f, 33.0f, 25.0f,
                      35.0f, 33.0f, 36.0f, 34.0f,
                      30.0f, 25.0f, 34.0f, 26.0f;
    for(int j = 0; j < 4; j++) {
        for(int k = 0; k < 4; k++) {
            if(!check(actual.values(j, k) == expectedValues(j, k), "MLMA aligned GRM values differ") ||
               !check(actual.counts(j, k) == expectedCounts(j, k), "MLMA aligned GRM counts differ") ||
               !check(actual.values(j, k) == actual.values(k, j), "MLMA aligned GRM values are not symmetric") ||
               !check(actual.counts(j, k) == actual.counts(k, j), "MLMA aligned GRM counts are not symmetric")) return false;
        }
    }
    return true;
}

template<typename Scalar>
bool testSubtractGrm(double tolerance) {
    MLMA::Matrix<Scalar> base(4, 4);
    base << 1.0, 2.0, 3.0, 4.0,
            2.0, 5.0, 6.0, 7.0,
            3.0, 6.0, 8.0, 9.0,
            4.0, 7.0, 9.0, 10.0;
    Eigen::MatrixXf baseN(4, 4);
    baseN << 10.0f, 11.0f, 12.0f, 13.0f,
             11.0f, 14.0f, 15.0f, 16.0f,
             12.0f, 15.0f, 17.0f, 18.0f,
             13.0f, 16.0f, 18.0f, 19.0f;
    MLMA::Matrix<Scalar> subtract(4, 4);
    subtract << 0.5, 1.0, 1.5, 2.0,
                1.0, 2.5, 3.0, 3.5,
                1.5, 3.0, 4.0, 4.5,
                2.0, 3.5, 4.5, 5.0;
    Eigen::MatrixXf subtractN(4, 4);
    subtractN << 1.0f, 2.0f, 3.0f, 4.0f,
                 2.0f, 3.0f, 4.0f, 5.0f,
                 3.0f, 4.0f, 5.0f, 6.0f,
                 4.0f, 5.0f, 6.0f, 7.0f;
    const std::vector<int> kp{2, 0, 3, 1};

    MLMA::subtractGrm(base, baseN, subtract, subtractN, kp);

    MLMA::Matrix<Scalar> expected(4, 4);
    expected << -2.0, 2.1875, 1.5, 4.444444444444444,
                2.1875, 5.346153846153846, 7.454545454545454, 7.857142857142857,
                1.5, 7.454545454545454, 10.1, 11.115384615384615,
                4.444444444444444, 7.857142857142857, 11.115384615384615, 11.40625;
    for(int j = 0; j < 4; j++) {
        for(int k = 0; k < 4; k++) {
            if(!check(close(base(j, k), expected(j, k), tolerance), "MLMA weighted GRM subtraction differs") ||
               !check(base(j, k) == base(k, j), "MLMA weighted GRM subtraction is not symmetric")) return false;
        }
    }
    return true;
}

template<typename Scalar>
bool testSmall(double tolerance) {
    float phenotype[] = {1.0f, 2.0f, 3.0f};
    MLMA::Matrix<Scalar> inverseVariance = 2.0 * MLMA::Matrix<Scalar>::Identity(3, 3);
    std::vector<std::pair<int, int>> calls;
    const MLMA::BlockReader reader = [&calls](int start, int count) {
        calls.emplace_back(start, count);
        Eigen::MatrixXf block(3, 3);
        block << 1.0f, 0.0f, 0.0f,
                 0.0f, 1.0f, 0.0f,
                 1.0f, 1.0f, 0.0f;
        return block;
    };
    const MLMA::Input<Scalar> input{phenotype, inverseVariance, 3, 3, reader};
    const MLMA::Result<Scalar> result = MLMA::run(input);
    if(!check(inverseVariance.rows() == 0 && inverseVariance.cols() == 0, "MLMA did not clear Vi") ||
       !check(calls == std::vector<std::pair<int, int>>{{0, 3}}, "MLMA small block calls differ") ||
       !check(close(result.beta[0], 2.0, tolerance) && close(result.se[0], 0.5, tolerance),
              "MLMA first unadjusted estimate differs") ||
       !check(close(result.beta[1], 2.5, tolerance) && close(result.se[1], 0.5, tolerance),
              "MLMA second unadjusted estimate differs") ||
       !check(result.pval[0] >= 0.0 && result.pval[0] <= 1.0 && result.pval[1] >= 0.0 && result.pval[1] <= 1.0,
              "MLMA p-values are invalid")) return false;

    MLMA::Matrix<Scalar> covariance = 2.0 * MLMA::Matrix<Scalar>::Identity(3, 3);
    MLMA::Matrix<Scalar> fixed = MLMA::Matrix<Scalar>::Ones(3, 1);
    const MLMA::CovariateInput<Scalar> covariateInput{
        phenotype, covariance, fixed, 1, 3, 3, reader, invert,
    };
    const MLMA::Result<Scalar> adjusted = MLMA::runWithCovariates(covariateInput);
    if(!check(covariance.rows() == 0 && covariance.cols() == 0, "MLMA covariate path did not clear Vi") ||
       !check(close(adjusted.beta[0], 0.0, tolerance) && close(adjusted.se[0], std::sqrt(0.75), tolerance),
              "MLMA first covariate-adjusted estimate differs") ||
       !check(close(adjusted.beta[1], 1.5, tolerance) && close(adjusted.se[1], std::sqrt(0.75), tolerance),
              "MLMA second covariate-adjusted estimate differs") ||
       !check(adjusted.pval[0] >= 0.0 && adjusted.pval[0] <= 1.0 &&
              adjusted.pval[1] >= 0.0 && adjusted.pval[1] <= 1.0,
              "MLMA covariate-adjusted p-values are invalid")) return false;

    MLMA::Matrix<Scalar> negative = -2.0 * MLMA::Matrix<Scalar>::Identity(3, 3);
    const MLMA::Input<Scalar> negativeInput{phenotype, negative, 3, 3, reader};
    const MLMA::Result<Scalar> sentinel = MLMA::run(negativeInput);
    return check(sentinel.pval[0] == 2.0 && sentinel.pval[1] == 2.0,
                 "MLMA sentinel p-values differ");
}

template<typename Scalar>
bool testLargeBlocks(double tolerance) {
    float phenotype[] = {0.0f, 1.0f};
    std::vector<std::pair<int, int>> calls;
    const MLMA::BlockReader reader = [&calls](int start, int count) {
        calls.emplace_back(start, count);
        Eigen::MatrixXf block(2, count);
        for(int column = 0; column < count; column++) {
            block(0, column) = 0.0f;
            block(1, column) = 1.0f;
        }
        return block;
    };
    MLMA::Matrix<Scalar> inverseVariance = MLMA::Matrix<Scalar>::Identity(2, 2);
    const MLMA::Input<Scalar> input{phenotype, inverseVariance, 2, 10001, reader};
    const MLMA::Result<Scalar> result = MLMA::run(input);
    if(!check(calls == std::vector<std::pair<int, int>>{{0, 10000}, {10000, 1}},
              "MLMA large block calls differ") ||
       !check(close(result.beta[10000], 1.0, tolerance) && close(result.se[10000], 1.0, tolerance),
              "MLMA second-block estimate differs")) return false;

    calls.clear();
    MLMA::Matrix<Scalar> covariance = MLMA::Matrix<Scalar>::Identity(2, 2);
    MLMA::Matrix<Scalar> fixed = MLMA::Matrix<Scalar>::Ones(2, 1);
    const MLMA::CovariateInput<Scalar> covariateInput{
        phenotype, covariance, fixed, 1, 2, 10001, reader, invert,
    };
    const MLMA::Result<Scalar> adjusted = MLMA::runWithCovariates(covariateInput);
    return check(calls == std::vector<std::pair<int, int>>{{0, 10000}, {10000, 1}},
                 "MLMA covariate large block calls differ") &&
        check(close(adjusted.beta[10000], 1.0, tolerance) &&
              close(adjusted.se[10000], std::sqrt(2.0), tolerance),
              "MLMA covariate second-block estimate differs");
}

}

int main() {
    return testAssociationWriter() && testLocoChromosomes() && testSampleMap() && testVarianceNames() && testPhenotype<float>() && testPhenotype<double>() && testAssociationPhenotype<float>() && testAssociationPhenotype<double>() && testLocoGrm<float>() && testLocoGrm<double>() &&
        testCopyGrm<float>() && testCopyGrm<double>() &&
        testCopyFlatGrm<float>() && testCopyFlatGrm<double>() &&
        testAlignGrmValues<float>() && testAlignGrmValues<double>() &&
        testAlignGrm<float>() && testAlignGrm<double>() &&
        testSubtractGrm<float>(2e-5) && testSubtractGrm<double>(2e-5) &&
        testSmall<float>(2e-5) && testSmall<double>(2e-5) &&
        testLargeBlocks<float>(2e-5) && testLargeBlocks<double>(2e-5) ? 0 : 1;
}
