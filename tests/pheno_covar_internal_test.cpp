#ifndef _WIN32

#include "data/individual/Covar.h"
#include "data/individual/Pheno.h"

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

std::filesystem::path case_dir(const std::string& name) {
    static int case_index = 0;
    const std::filesystem::path path = std::filesystem::temp_directory_path() /
                                       ("gcta_pheno_covar_" + std::to_string(getpid()) + "_" +
                                        std::to_string(case_index++) + "_" + name);
    std::filesystem::create_directories(path);
    return path;
}

bool run_case(const std::function<void()>& action, const std::string& label) {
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

bool expect_death(const std::function<void()>& action, const std::string& label) {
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

std::filesystem::path write_fam(const std::filesystem::path& directory,
                                const std::vector<int>& sexes) {
    const std::filesystem::path fam = directory / "data.fam";
    std::ofstream stream(fam);
    for (std::size_t index = 0; index < sexes.size(); index++) {
        stream << "F1 I" << index << " 0 0 " << sexes[index] << " -9\n";
    }
    return fam;
}

std::filesystem::path write_phenotypes(const std::filesystem::path& directory) {
    const std::filesystem::path path = directory / "pheno.txt";
    std::ofstream stream(path);
    stream << "F1 I0 0.5 10\n";
    stream << "F1 I1 1.5 11\n";
    stream << "F1 I2 2.5 12\n";
    stream << "F1 I3 -9 13\n";
    return path;
}

bool test_pheno_fam_and_filters() {
    const std::filesystem::path directory = case_dir("pheno_fam");
    write_fam(directory, {1, 2, 0, 1});
    return run_case(
        [&directory] {
            std::map<std::string, std::vector<std::string>> options = {
                {"--bfile", {(directory / "data").string()}}};
            Pheno::register_option(options);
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
            Pheno::register_option(options);
            Pheno second;
            second.filter_keep_index(full);
            check(second.count_keep() == 4, "full filter_keep_index changed the sample count");
            second.filter_sex();
            check(second.get_index_keep().size() == 3, "filter_sex count differs");
            check(second.count_male() == 2, "filter_sex male count differs");
            check(second.get_sex_valid_raw_index().size() == 3, "filter_sex saved indices differ");
            check(second.get_male_raw_index().size() == 2, "filter_sex male raw indices differ");
        },
        "phenotype filters");
}

bool test_pheno_phenotypes() {
    const std::filesystem::path directory = case_dir("pheno_values");
    write_fam(directory, {1, 1, 1, 1});
    const std::filesystem::path pheno = write_phenotypes(directory);
    return run_case(
        [&directory, &pheno] {
            std::map<std::string, std::vector<std::string>> options = {
                {"--bfile", {(directory / "data").string()}},
                {"--pheno", {pheno.string()}},
                {"--mpheno", {"1"}}};
            Pheno::register_option(options);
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

bool test_pheno_save_failure() {
    const std::filesystem::path directory = case_dir("pheno_save_failure");
    write_fam(directory, {1, 1});
    return expect_death(
        [&directory] {
            std::map<std::string, std::vector<std::string>> options = {
                {"--bfile", {(directory / "data").string()}}};
            Pheno::register_option(options);
            Pheno instance;
            instance.save_pheno((directory / "missing" / "nested" / "saved.fam").string());
        },
        "save_pheno failure");
}

bool test_pheno_sublist_keep_row() {
    const std::filesystem::path directory = case_dir("pheno_keep_row");
    const std::filesystem::path list = directory / "pheno.txt";
    std::ofstream stream(list);
    stream << "F1 I0 0.5 10 100\n";
    stream << "F1 I1 1.5 11 101\n";
    stream << "F1 I2 2.5 12 102\n";
    stream.close();
    return run_case(
        [&list] {
            std::vector<std::vector<double>> phenos;
            std::vector<int> keep_row = {0, 1};
            const std::vector<std::string> ids = Pheno::read_sublist(list.string(), &phenos, &keep_row);
            check(ids.size() == 3, "keep-row subject count differs");
            check(phenos.size() == 2, "keep-row phenotype column count differs");
            check(phenos[0].size() == 3, "keep-row phenotype row count differs");
            check(std::fabs(phenos[0][0] - 0.5) < 1e-12 && std::fabs(phenos[1][2] - 12.0) < 1e-12,
                  "keep-row phenotype values differ");
        },
        "read_sublist keep row");
}

bool test_pheno_fatal_inputs() {
    const std::filesystem::path directory = case_dir("pheno_fatal");
    const std::filesystem::path empty = directory / "empty.txt";
    std::ofstream(empty).close();
    const std::filesystem::path two = directory / "two.txt";
    std::ofstream(two) << "F1 I0\nF1 I1\n";
    const std::filesystem::path short_line = directory / "short.txt";
    std::ofstream(short_line) << "F1 I0 0.5\nF1 I1\n";
    const std::filesystem::path too_few = directory / "few.txt";
    std::ofstream(too_few) << "F1 I0 0.5\nF1 I1 1.5\n";
    bool ok = true;
    ok = expect_death([&empty] { Pheno::read_sublist(empty.string(), nullptr); }, "empty sublist") && ok;
    ok = expect_death(
             [&two] {
                 std::vector<std::vector<double>> phenos;
                 Pheno::read_sublist(two.string(), &phenos);
             },
             "two-column phenotype sublist") &&
         ok;
    ok = expect_death(
             [&short_line] {
                 std::vector<std::vector<double>> phenos;
                 Pheno::read_sublist(short_line.string(), &phenos);
             },
             "short phenotype line") &&
         ok;
    ok = expect_death(
             [&too_few] {
                 std::vector<std::vector<double>> phenos;
                 std::vector<int> keep_row = {3};
                 Pheno::read_sublist(too_few.string(), &phenos, &keep_row);
             },
             "missing selected phenotype column") &&
         ok;
    ok = expect_death([] { Pheno::process_main(); }, "phenotype module main") && ok;
    ok = expect_death(
             [] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--mpheno", {"1"}}};
                 Pheno::register_option(options);
             },
             "mpheno without phenotype") &&
         ok;
    return ok;
}

void write_covar_files(const std::filesystem::path& directory) {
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

std::vector<std::string> sample_ids() {
    return {"F1\tI0", "F1\tI1", "F1\tI2", "F1\tI3"};
}

bool test_pheno_multi_sample_checks() {
    const std::filesystem::path directory = case_dir("pheno_multi_sample");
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
    const std::filesystem::path same_list = directory / "same.txt";
    std::ofstream(same_list) << first.string() << "\n"
                             << second.string() << "\n";
    const std::filesystem::path different_list = directory / "different.txt";
    std::ofstream(different_list) << first.string() << "\n"
                                  << different.string() << "\n";
    bool ok = true;
    ok = run_case(
             [&same_list] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--mpfile", {same_list.string()}}};
                 Pheno::register_option(options);
                 Pheno instance;
                 check(instance.count_keep() == 2, "multi-sample check count differs");
             },
             "multi-sample identical files") &&
         ok;
    return ok;
}

bool test_pheno_fatal_readers() {
    const std::filesystem::path directory = case_dir("pheno_fatal_readers");
    const std::filesystem::path sample = directory / "bad.sample";
    std::ofstream(sample) << "ID_1 ID_2 missing sex\n1 2 3 D\n";
    bool ok = true;
    ok = expect_death(
             [&directory] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--bfile", {(directory / "absent").string()}}};
                 Pheno::register_option(options);
                 Pheno instance;
             },
             "missing FAM file") &&
         ok;
    ok = expect_death(
             [&sample] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--sample", {sample.string()}}};
                 Pheno::register_option(options);
                 Pheno instance;
             },
             "invalid Oxford sample header") &&
         ok;
    ok = expect_death(
             [&directory] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--sample", {(directory / "absent.sample").string()}}};
                 Pheno::register_option(options);
                 Pheno instance;
             },
             "missing Oxford sample file") &&
         ok;
    ok = expect_death([] { Pheno instance; }, "no phenotype source") && ok;
    const std::filesystem::path pheno = write_phenotypes(directory);
    ok = expect_death(
             [&directory, &pheno] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--bfile", {(directory / "absent").string()}},
                     {"--pheno", {pheno.string()}},
                     {"--mpheno", {"not-a-number"}}};
                 Pheno::register_option(options);
                 Pheno instance;
             },
             "non-numeric mpheno") &&
         ok;
    ok = expect_death(
             [&directory] { Pheno::read_sublist((directory / "absent.txt").string(), nullptr); },
             "missing sublist") &&
         ok;
    return ok;
}

bool test_covar_combinations() {
    const std::filesystem::path directory = case_dir("covar_combinations");
    write_covar_files(directory);
    bool ok = true;
    for (int mask = 1; mask < 16; mask++) {
        ok = run_case(
                 [&directory, mask] {
                     std::map<std::string, std::vector<std::string>> options;
                     if (mask & 1) options["--qcovar"] = {(directory / "qcovar.txt").string()};
                     if (mask & 2) options["--covar"] = {(directory / "covar.txt").string()};
                     if (mask & 4) options["--rcovar"] = {(directory / "rcovar.txt").string()};
                     if (mask & 8) options["--envir"] = {(directory / "envir.txt").string()};
                     Covar::register_option(options);
                     Covar covar;
                     check(covar.has_covar(), "covariate combination has no covariates");
                     check(covar.has_envir() == ((mask & 8) != 0), "environment flag differs");
                     std::vector<double> values;
                     std::vector<uint32_t> index;
                     check(covar.get_covar_x_raw(sample_ids(), values, index), "raw design failed");
                     const std::size_t raw_columns = static_cast<std::size_t>((mask & 1 ? 2 : 0) +
                                                                              (mask & 2 ? 1 : 0) +
                                                                              (mask & 4 ? 1 : 0));
                     check(index.size() == 4 && values.size() == raw_columns * 4,
                           "raw design size differs");
                     check(covar.get_covar_x(sample_ids(), values, index), "contrast design failed");
                     const std::size_t contrast_columns = static_cast<std::size_t>((mask & 1 ? 2 : 0) +
                                                                                   (mask & 2 ? 1 : 0) +
                                                                                   (mask & 4 ? 2 : 0) +
                                                                                   (mask & 8 ? 1 : 0));
                     check(values.size() == contrast_columns * 4, "contrast design size differs");
                     if (mask & 8) {
                         check(covar.get_envir_x(sample_ids(), values, index), "environment design failed");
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

bool test_covar_mapping_and_reads() {
    const std::filesystem::path directory = case_dir("covar_mapping");
    write_covar_files(directory);
    bool ok = true;
    ok = run_case(
             [&directory] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--covar", {(directory / "covar.txt").string()}},
                     {"--rcovar", {(directory / "rcovar.txt").string()}}};
                 Covar::register_option(options);
                 Covar covar;
                 std::vector<std::vector<std::string>> order = {{"B", "A"}};
                 check(covar.set_covar_mapping(false, &order), "covariate mapping failed");
                 std::vector<std::vector<std::string>> ranked_order = {{"H", "M", "L"}};
                 check(covar.set_covar_mapping(true, &ranked_order), "ranked mapping failed");
                 std::vector<std::vector<double>> values;
                 std::vector<std::string> subjects;
                 std::vector<int> keep_row = {1, 2};
                 Covar::read_covar((directory / "qcovar.txt").string(), subjects, &values, nullptr, &keep_row);
                 check(subjects.size() == 4 && values.size() == 2, "keep-row covariate count differs");
                 check(values[0].size() == 4, "keep-row covariate row count differs");
                 check(std::fabs(values[0][0] - 0.0) < 1e-12 &&
                           std::fabs(values[1][2] - 3.0) < 1e-12,
                       "keep-row covariate values differ");
             },
             "covariate mapping and keep rows") &&
         ok;
    ok = expect_death(
             [&directory] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--covar", {(directory / "covar.txt").string()}}};
                 Covar::register_option(options);
                 Covar covar;
                 std::vector<std::vector<std::string>> order = {{"A", "B"}, {"A", "B"}};
                 covar.set_covar_mapping(false, &order);
             },
             "covariate mapping size") &&
         ok;
    ok = expect_death(
             [&directory] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--covar", {(directory / "covar.txt").string()}}};
                 Covar::register_option(options);
                 Covar covar;
                 std::vector<std::vector<std::string>> order = {{"A", "C"}};
                 covar.set_covar_mapping(false, &order);
             },
             "covariate mapping element") &&
         ok;
    ok = expect_death(
             [&directory] {
                 std::vector<std::string> subjects;
                 std::vector<std::vector<double>> values;
                 std::vector<int> keep_row = {4};
                 Covar::read_covar((directory / "qcovar.txt").string(), subjects, &values, nullptr, &keep_row);
             },
             "covariate keep column beyond header") &&
         ok;
    const std::filesystem::path two_columns = directory / "two_columns.txt";
    std::ofstream(two_columns) << "F1 I0\nF1 I1\n";
    ok = expect_death(
             [&two_columns] {
                 std::vector<std::string> subjects;
                 std::vector<std::vector<double>> values;
                 Covar::read_covar(two_columns.string(), subjects, &values);
             },
             "covariate two-column file") &&
         ok;
    ok = expect_death([] { Covar::process_main(); }, "covariate module main") && ok;
    ok = expect_death(
             [&directory] {
                 std::vector<std::string> subjects;
                 std::vector<std::vector<double>> values;
                 Covar::read_covar((directory / "absent.txt").string(), subjects, &values);
             },
             "missing covariate file") &&
         ok;

    const std::filesystem::path levels = directory / "levels.txt";
    std::ofstream(levels) << "#FID IID C\nF1 I0 A\nF1 I1 B\nF1 I2 C\nF1 I3 A\n";
    ok = expect_death(
             [&directory, &levels] {
                 std::map<std::string, std::vector<std::string>> options = {
                     {"--covar", {levels.string()}},
                     {"--covar-maxlevel", {"1"}}};
                 Covar::register_option(options);
                 Covar covar;
             },
             "covariate level limit") &&
         ok;
    return ok;
}

} // namespace

int main() {
    bool ok = true;
    ok = test_pheno_fam_and_filters() && ok;
    ok = test_pheno_phenotypes() && ok;
    ok = test_pheno_save_failure() && ok;
    ok = test_pheno_sublist_keep_row() && ok;
    ok = test_pheno_fatal_inputs() && ok;
    ok = test_pheno_multi_sample_checks() && ok;
    ok = test_pheno_fatal_readers() && ok;
    ok = test_covar_combinations() && ok;
    ok = test_covar_mapping_and_reads() && ok;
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
