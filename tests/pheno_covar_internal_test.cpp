#ifndef _WIN32

#include "individual/Covar.h"
#include "individual/Pheno.h"

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <string>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

std::filesystem::path caseDir(const std::string& name) {
    static int caseIndex = 0;
    const std::filesystem::path path = std::filesystem::temp_directory_path() /
                                       ("gcta_pheno_covar_" + std::to_string(getpid()) + "_" +
                                        std::to_string(caseIndex++) + "_" + name);
    std::filesystem::create_directories(path);
    return path;
}

bool runCase(const std::function<void()>& action, const std::string& label) {
    std::cout.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork " + label);
    if (child == 0) {
        action();
        _exit(0);
    }
    int status = 0;
    if (waitpid(child, &status, 0) != child) return check(false, "could not wait for " + label);
    if (!WIFEXITED(status)) return check(false, label + " did not exit normally");
    return check(WEXITSTATUS(status) == 0, label + " failed");
}

bool expectDeath(const std::function<void()>& action, const std::string& label) {
    std::cout.flush();
    const pid_t child = fork();
    if (child < 0) return check(false, "could not fork " + label);
    if (child == 0) {
        action();
        _exit(0);
    }
    int status = 0;
    if (waitpid(child, &status, 0) != child) return check(false, "could not wait for " + label);
    if (!WIFEXITED(status)) return check(false, label + " did not exit normally");
    return check(WEXITSTATUS(status) != 0, label + " was accepted");
}

std::filesystem::path writeFam(const std::filesystem::path& directory,
                               const std::vector<int>& sexes) {
    const std::filesystem::path fam = directory / "data.fam";
    std::ofstream stream(fam);
    for (std::size_t index = 0; index < sexes.size(); index++) {
        stream << "F1 I" << index << " 0 0 " << sexes[index] << " -9\n";
    }
    return fam;
}

std::filesystem::path writePhenotypes(const std::filesystem::path& directory) {
    const std::filesystem::path path = directory / "pheno.txt";
    std::ofstream stream(path);
    stream << "F1 I0 0.5 10\n";
    stream << "F1 I1 1.5 11\n";
    stream << "F1 I2 2.5 12\n";
    stream << "F1 I3 -9 13\n";
    return path;
}

bool testPhenoFamAndFilters() {
    const std::filesystem::path directory = caseDir("pheno_fam");
    writeFam(directory, {1, 2, 0, 1});
    return runCase(
        [&directory] {
            std::map<std::string, std::vector<std::string>> options = {
                {"--bfile", {(directory / "data").string()}}};
            Pheno::registerOption(options);
            Pheno pheno;
            check(pheno.count_keep() == 4, "unexpected phenotype sample count");
            std::vector<std::string> ids = pheno.get_id(0, 3);
            check(ids.size() == 4 && ids[0].find("I0") != std::string::npos,
                  "phenotype IDs differ");

            std::vector<uint32_t> subset = {0, 2};
            pheno.filter_keep_index(subset);
            check(pheno.count_keep() == 2, "filter_keep_index count differs");
            std::vector<uint32_t>& kept = pheno.get_index_keep();
            check(kept.size() == 2 && kept[0] == 0 && kept[1] == 2,
                  "filter_keep_index indices differ");

            std::vector<uint32_t> full = {0, 1, 2, 3};
            Pheno::registerOption(options);
            Pheno second;
            second.filter_keep_index(full);
            check(second.count_keep() == 4, "full filter_keep_index changed the sample count");
            second.filter_sex();
            check(second.get_index_keep().size() == 3, "filter_sex count differs");
            check(second.count_male() == 2, "filter_sex male count differs");
            check(second.getSexValidRawIndex().size() == 3, "filter_sex saved indices differ");
            check(second.getMaleRawIndex().size() == 2, "filter_sex male raw indices differ");
        },
        "phenotype filters");
}

bool testPhenoPhenotypes() {
    const std::filesystem::path directory = caseDir("pheno_values");
    writeFam(directory, {1, 1, 1, 1});
    const std::filesystem::path pheno = writePhenotypes(directory);
    return runCase(
        [&directory, &pheno] {
            std::map<std::string, std::vector<std::string>> options = {
                {"--bfile", {(directory / "data").string()}},
                {"--pheno", {pheno.string()}},
                {"--mpheno", {"1"}}};
            Pheno::registerOption(options);
            Pheno instance;
            check(instance.count_keep() == 3, "missing phenotype sample count differs");
            std::vector<std::string> ids;
            std::vector<double> values;
            instance.get_pheno(ids, values);
            check(ids.size() == 3 && values.size() == 3, "get_pheno size differs");
            check(std::fabs(values[0] - 0.5) < 1e-12 && std::fabs(values[2] - 2.5) < 1e-12,
                  "get_pheno values differ");
            instance.save_pheno((directory / "saved.fam").string());
            check(std::filesystem::exists(directory / "saved.fam"), "saved phenotype file missing");
        },
        "phenotype values");
}

bool testPhenoSaveFailure() {
    const std::filesystem::path directory = caseDir("pheno_save_failure");
    writeFam(directory, {1, 1});
    return expectDeath(
        [&directory] {
            std::map<std::string, std::vector<std::string>> options = {
                {"--bfile", {(directory / "data").string()}}};
            Pheno::registerOption(options);
            Pheno instance;
            instance.save_pheno((directory / "missing" / "nested" / "saved.fam").string());
        },
        "save_pheno failure");
}

bool testPhenoSublistKeepRow() {
    const std::filesystem::path directory = caseDir("pheno_keep_row");
    const std::filesystem::path list = directory / "pheno.txt";
    std::ofstream stream(list);
    stream << "F1 I0 0.5 10 100\n";
    stream << "F1 I1 1.5 11 101\n";
    stream << "F1 I2 2.5 12 102\n";
    stream.close();
    return runCase(
        [&list] {
            std::vector<std::vector<double>> phenos;
            std::vector<int> keepRow = {0, 1};
            const std::vector<std::string> ids = Pheno::read_sublist(list.string(), &phenos, &keepRow);
            check(ids.size() == 3, "keep-row subject count differs");
            check(phenos.size() == 2, "keep-row phenotype column count differs");
            check(phenos[0].size() == 3, "keep-row phenotype row count differs");
            check(std::fabs(phenos[0][0] - 0.5) < 1e-12 && std::fabs(phenos[1][2] - 12.0) < 1e-12,
                  "keep-row phenotype values differ");
        },
        "read_sublist keep row");
}

bool testPhenoFatalInputs() {
    const std::filesystem::path directory = caseDir("pheno_fatal");
    const std::filesystem::path empty = directory / "empty.txt";
    std::ofstream(empty).close();
    const std::filesystem::path two = directory / "two.txt";
    std::ofstream(two) << "F1 I0\nF1 I1\n";
    const std::filesystem::path shortLine = directory / "short.txt";
    std::ofstream(shortLine) << "F1 I0 0.5\nF1 I1\n";
    const std::filesystem::path tooFew = directory / "few.txt";
    std::ofstream(tooFew) << "F1 I0 0.5\nF1 I1 1.5\n";
    bool ok = true;
    ok = expectDeath([&empty] { Pheno::read_sublist(empty.string(), nullptr); }, "empty sublist") && ok;
    ok = expectDeath(
             [&two] {
                 std::vector<std::vector<double>> phenos;
                 Pheno::read_sublist(two.string(), &phenos);
             },
             "two-column phenotype sublist") &&
         ok;
    ok = expectDeath(
             [&shortLine] {
                 std::vector<std::vector<double>> phenos;
                 Pheno::read_sublist(shortLine.string(), &phenos);
             },
             "short phenotype line") &&
         ok;
    ok = expectDeath(
             [&tooFew] {
                 std::vector<std::vector<double>> phenos;
                 std::vector<int> keepRow = {3};
                 Pheno::read_sublist(tooFew.string(), &phenos, &keepRow);
             },
             "missing selected phenotype column") &&
         ok;
    ok = expectDeath([] { Pheno::processMain(); }, "phenotype module main") && ok;
    ok = expectDeath(
             [] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--mpheno", {"1"}}};
                 Pheno::registerOption(options);
             },
             "mpheno without phenotype") &&
         ok;
    return ok;
}

void writeCovarFiles(const std::filesystem::path& directory) {
    std::ofstream qcovar(directory / "qcovar.txt");
    qcovar << "#FID IID Q1 Q2\n";
    for (int index = 0; index < 4; index++) {
        qcovar << "F1 I" << index << " " << 0.5 * index << " " << 1.5 * index << "\n";
    }
    std::ofstream covar(directory / "covar.txt");
    covar << "#FID IID C\n";
    covar << "F1 I0 A\nF1 I1 B\nF1 I2 A\nF1 I3 B\n";
    std::ofstream rcovar(directory / "rcovar.txt");
    rcovar << "#FID IID R\n";
    rcovar << "F1 I0 L\nF1 I1 M\nF1 I2 H\nF1 I3 L\n";
    std::ofstream envir(directory / "envir.txt");
    for (int index = 0; index < 4; index++) {
        envir << "F1 I" << index << " " << 0.25 * index << "\n";
    }
}

std::vector<std::string> sampleIds() {
    return {"F1\tI0", "F1\tI1", "F1\tI2", "F1\tI3"};
}

bool testPhenoMultiSampleChecks() {
    const std::filesystem::path directory = caseDir("pheno_multi_sample");
    const std::filesystem::path first = directory / "first.psam";
    const std::filesystem::path second = directory / "second.psam";
    const std::filesystem::path different = directory / "different.psam";
    {
        std::ofstream stream(first);
        stream << "#FID IID PAT MAT SEX\nF1 I0 0 0 1\nF1 I1 0 0 2\n";
    }
    {
        std::ofstream stream(second);
        stream << "#FID IID PAT MAT SEX\nF1 I0 0 0 1\nF1 I1 0 0 2\n";
    }
    {
        std::ofstream stream(different);
        stream << "#FID IID PAT MAT SEX\nF2 J0 0 0 1\nF2 J1 0 0 2\n";
    }
    const std::filesystem::path sameList = directory / "same.txt";
    std::ofstream(sameList) << first.string() << "\n"
                            << second.string() << "\n";
    const std::filesystem::path differentList = directory / "different.txt";
    std::ofstream(differentList) << first.string() << "\n"
                                 << different.string() << "\n";
    bool ok = true;
    ok = runCase(
             [&sameList] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--mpfile", {sameList.string()}}};
                 Pheno::registerOption(options);
                 Pheno instance;
                 check(instance.count_keep() == 2, "multi-sample check count differs");
             },
             "multi-sample identical files") &&
         ok;
    return ok;
}

bool testPhenoFatalReaders() {
    const std::filesystem::path directory = caseDir("pheno_fatal_readers");
    const std::filesystem::path sample = directory / "bad.sample";
    std::ofstream(sample) << "ID_1 ID_2 missing sex\n1 2 3 D\n";
    bool ok = true;
    ok = expectDeath(
             [&directory] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--bfile", {(directory / "absent").string()}}};
                 Pheno::registerOption(options);
                 Pheno instance;
             },
             "missing FAM file") &&
         ok;
    ok = expectDeath(
             [&sample] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--sample", {sample.string()}}};
                 Pheno::registerOption(options);
                 Pheno instance;
             },
             "invalid Oxford sample header") &&
         ok;
    ok = expectDeath(
             [&directory] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--sample", {(directory / "absent.sample").string()}}};
                 Pheno::registerOption(options);
                 Pheno instance;
             },
             "missing Oxford sample file") &&
         ok;
    ok = expectDeath([] { Pheno instance; }, "no phenotype source") && ok;
    const std::filesystem::path pheno = writePhenotypes(directory);
    ok = expectDeath(
             [&directory, &pheno] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--bfile", {(directory / "absent").string()}},
                     {"--pheno", {pheno.string()}},
                     {"--mpheno", {"not-a-number"}}};
                 Pheno::registerOption(options);
                 Pheno instance;
             },
             "non-numeric mpheno") &&
         ok;
    ok = expectDeath(
             [&directory] { Pheno::read_sublist((directory / "absent.txt").string(), nullptr); },
             "missing sublist") &&
         ok;
    return ok;
}

bool testCovarCombinations() {
    const std::filesystem::path directory = caseDir("covar_combinations");
    writeCovarFiles(directory);
    bool ok = true;
    for (int mask = 1; mask < 16; mask++) {
        ok = runCase(
                 [&directory, mask] {
                     std::map<std::string, std::vector<std::string>> options;
                     if (mask & 1) options["--qcovar"] = {(directory / "qcovar.txt").string()};
                     if (mask & 2) options["--covar"] = {(directory / "covar.txt").string()};
                     if (mask & 4) options["--rcovar"] = {(directory / "rcovar.txt").string()};
                     if (mask & 8) options["--envir"] = {(directory / "envir.txt").string()};
                     Covar::registerOption(options);
                     Covar covar;
                     check(covar.hasCovar(), "covariate combination has no covariates");
                     check(covar.hasEnvir() == ((mask & 8) != 0), "environment flag differs");
                     std::vector<double> values;
                     std::vector<uint32_t> index;
                     check(covar.getCovarXRaw(sampleIds(), values, index), "raw design failed");
                     const std::size_t rawColumns = static_cast<std::size_t>((mask & 1 ? 2 : 0) +
                                                                             (mask & 2 ? 1 : 0) +
                                                                             (mask & 4 ? 1 : 0));
                     check(index.size() == 4 && values.size() == rawColumns * 4,
                           "raw design size differs");
                     check(covar.getCovarX(sampleIds(), values, index), "contrast design failed");
                     const std::size_t contrastColumns = static_cast<std::size_t>((mask & 1 ? 2 : 0) +
                                                                                  (mask & 2 ? 1 : 0) +
                                                                                  (mask & 4 ? 2 : 0) +
                                                                                  (mask & 8 ? 1 : 0));
                     check(values.size() == contrastColumns * 4, "contrast design size differs");
                     if (mask & 8) {
                         check(covar.getEnvirX(sampleIds(), values, index), "environment design failed");
                         check(values.size() == 4, "environment design size differs");
                         check(std::fabs(values[0]) < 1e-12 && std::fabs(values[3] - 0.75) < 1e-12,
                               "environment values differ");
                     }
                 },
                 "covariate combination " + std::to_string(mask)) &&
             ok;
    }
    return ok;
}

bool testCovarMappingAndReads() {
    const std::filesystem::path directory = caseDir("covar_mapping");
    writeCovarFiles(directory);
    bool ok = true;
    ok = runCase(
             [&directory] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--covar", {(directory / "covar.txt").string()}},
                     {"--rcovar", {(directory / "rcovar.txt").string()}}};
                 Covar::registerOption(options);
                 Covar covar;
                 std::vector<std::vector<std::string>> order = {{"B", "A"}};
                 check(covar.setCovarMapping(false, &order), "covariate mapping failed");
                 std::vector<std::vector<std::string>> rankedOrder = {{"H", "M", "L"}};
                 check(covar.setCovarMapping(true, &rankedOrder), "ranked mapping failed");
                 std::vector<std::vector<double>> values;
                 std::vector<std::string> subjects;
                 std::vector<int> keepRow = {1, 2};
                 Covar::read_covar((directory / "qcovar.txt").string(), subjects, &values, nullptr, &keepRow);
                 check(subjects.size() == 4 && values.size() == 2, "keep-row covariate count differs");
                 check(values[0].size() == 4, "keep-row covariate row count differs");
                 check(std::fabs(values[0][0] - 0.0) < 1e-12 &&
                           std::fabs(values[1][2] - 3.0) < 1e-12,
                       "keep-row covariate values differ");
             },
             "covariate mapping and keep rows") &&
         ok;
    ok = expectDeath(
             [&directory] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--covar", {(directory / "covar.txt").string()}}};
                 Covar::registerOption(options);
                 Covar covar;
                 std::vector<std::vector<std::string>> order = {{"A", "B"}, {"A", "B"}};
                 covar.setCovarMapping(false, &order);
             },
             "covariate mapping size") &&
         ok;
    ok = expectDeath(
             [&directory] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--covar", {(directory / "covar.txt").string()}}};
                 Covar::registerOption(options);
                 Covar covar;
                 std::vector<std::vector<std::string>> order = {{"A", "C"}};
                 covar.setCovarMapping(false, &order);
             },
             "covariate mapping element") &&
         ok;
    ok = expectDeath(
             [&directory] {
                 std::vector<std::string> subjects;
                 std::vector<std::vector<double>> values;
                 std::vector<int> keepRow = {4};
                 Covar::read_covar((directory / "qcovar.txt").string(), subjects, &values, nullptr, &keepRow);
             },
             "covariate keep column beyond header") &&
         ok;
    const std::filesystem::path twoColumns = directory / "two_columns.txt";
    std::ofstream(twoColumns) << "F1 I0\nF1 I1\n";
    ok = expectDeath(
             [&twoColumns] {
                 std::vector<std::string> subjects;
                 std::vector<std::vector<double>> values;
                 Covar::read_covar(twoColumns.string(), subjects, &values);
             },
             "covariate two-column file") &&
         ok;
    ok = expectDeath([] { Covar::processMain(); }, "covariate module main") && ok;
    ok = expectDeath(
             [&directory] {
                 std::vector<std::string> subjects;
                 std::vector<std::vector<double>> values;
                 Covar::read_covar((directory / "absent.txt").string(), subjects, &values);
             },
             "missing covariate file") &&
         ok;

    const std::filesystem::path levels = directory / "levels.txt";
    std::ofstream(levels) << "#FID IID C\nF1 I0 A\nF1 I1 B\nF1 I2 C\nF1 I3 A\n";
    ok = expectDeath(
             [&directory, &levels] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--covar", {levels.string()}},
                     {"--covar-maxlevel", {"1"}}};
                 Covar::registerOption(options);
                 Covar covar;
             },
             "covariate level limit") &&
         ok;
    return ok;
}

} // namespace

int main() {
    bool ok = true;
    ok = testPhenoFamAndFilters() && ok;
    ok = testPhenoPhenotypes() && ok;
    ok = testPhenoSaveFailure() && ok;
    ok = testPhenoSublistKeepRow() && ok;
    ok = testPhenoFatalInputs() && ok;
    ok = testPhenoMultiSampleChecks() && ok;
    ok = testPhenoFatalReaders() && ok;
    ok = testCovarCombinations() && ok;
    ok = testCovarMappingAndReads() && ok;
    if (!ok) return 1;
    std::cout << "pheno/covar internal tests passed" << std::endl;
    return 0;
}

#else

#include <iostream>

int main() {
    std::cout << "pheno/covar internal tests skipped on Windows" << std::endl;
    return 0;
}

#endif
