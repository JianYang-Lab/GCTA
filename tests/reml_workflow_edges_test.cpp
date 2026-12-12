#include "analysis/reml/BivariateREMLWorkflow.h"
#include "analysis/reml/UnivariateREMLWorkflow.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>
#include <system_error>
#include <vector>

#ifndef _WIN32
#include <sys/wait.h>
#include <unistd.h>
#endif

namespace {

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << message << std::endl;
    return false;
}

std::string strip_ansi(std::string text) {
    std::string clean;
    for (std::size_t i = 0; i < text.size();) {
        if (text[i] == '\033' && i + 1 < text.size() && text[i + 1] == '[') {
            i += 2;
            while (i < text.size() && text[i] != 'm') i++;
            if (i < text.size()) i++;
            continue;
        }
        clean += text[i++];
    }
    return clean;
}

bool expect_contains(const std::string& console, const std::string& text,
                     const std::string& label) {
    if (console.find(text) != std::string::npos) return true;
    std::cerr << label << ": console does not contain [" << text << "]\n"
              << console << std::endl;
    return false;
}

long process_id() {
#ifdef _WIN32
    return 0;
#else
    return static_cast<long>(getpid());
#endif
}

class TempDirectory {
  public:
    TempDirectory() {
        const auto stamp = std::chrono::high_resolution_clock::now()
                               .time_since_epoch()
                               .count();
        path_ = std::filesystem::temp_directory_path() /
                ("gcta_reml_workflow_edges_" + std::to_string(stamp) + "_" +
                 std::to_string(process_id()));
        std::filesystem::create_directories(path_);
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path_, error);
    }
    bool valid() const {
        return std::filesystem::is_directory(path_);
    }

    std::filesystem::path path_;
};

std::string read_file(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(input)),
                       std::istreambuf_iterator<char>());
}

void write_text(const std::filesystem::path& path, const std::string& text) {
    std::ofstream output(path, std::ios::binary);
    output << text;
}

struct Id {
    std::string family_;
    std::string individual_;
};

std::vector<Id> make_ids(int count) {
    std::vector<Id> ids;
    for (int i = 0; i < count; i++) {
        ids.push_back({"F" + std::to_string(i / 4), "I" + std::to_string(i)});
    }
    return ids;
}

// Lower-triangle binary GRM with a unit diagonal. The first off-diagonal pair
// is set to 0.99 so a 0.9 cutoff prunes one sample; every other pair is 0.5.
void write_grm(const std::string& prefix, const std::vector<Id>& ids) {
    std::ofstream id_file(prefix + ".grm.id");
    for (const Id& id : ids) {
        id_file << id.family_ << "\t" << id.individual_ << "\n";
    }
    id_file.close();

    const int count = static_cast<int>(ids.size());
    std::ofstream matrix_file(prefix + ".grm.bin", std::ios::binary);
    for (int i = 0; i < count; i++) {
        for (int j = 0; j <= i; j++) {
            float value = static_cast<float>(0.02 + 0.01 * ((3 * i + 7 * j) % 5));
            if (i == j) value = static_cast<float>(1.0 + 0.05 * (i % 4));
            if ((i == 11 && j == 12) || (i == 12 && j == 11)) value = 0.99f;
            matrix_file.write(reinterpret_cast<const char*>(&value), sizeof(float));
        }
    }
    matrix_file.close();

    std::ofstream count_file(prefix + ".grm.N.bin", std::ios::binary);
    for (int i = 0; i < count; i++) {
        for (int j = 0; j <= i; j++) {
            float value = static_cast<float>(i == 12 ? 100.0 : 1000000.0 + (i % 3));
            count_file.write(reinterpret_cast<const char*>(&value), sizeof(float));
        }
    }
}

struct Fixture {
    TempDirectory directory_;
    std::filesystem::path root_;
    std::vector<Id> ids_;
    std::string grm_;
    std::string grm_permuted_;
    std::string grm_small_;
    std::string grm_list_;
    std::string phenotype_;
    std::string binary_phenotype_;
    std::string qcovar_;
    std::string covar_;
    std::string qenvir_;
    std::string envir_;
    std::string weight_;
    std::string keep_;
    std::string remove_;
    std::string sex_;
};

Fixture make_fixture() {
    Fixture fixture;
    fixture.root_ = fixture.directory_.path_;
    fixture.ids_ = make_ids(14);
    fixture.grm_ = (fixture.root_ / "shared").string();
    write_grm(fixture.grm_, fixture.ids_);

    // The same GRM with its IDs in reverse order exercises the legacy ID
    // matching of the multiple-GRM path.
    const std::string permuted_directory = (fixture.root_ / "permuted").string();
    std::filesystem::create_directories(permuted_directory);
    fixture.grm_permuted_ = permuted_directory;
    {
        std::vector<Id> reversed(fixture.ids_.rbegin(), fixture.ids_.rend());
        write_grm(fixture.grm_permuted_, reversed);
    }
    fixture.grm_small_ = (fixture.root_ / "small").string();
    write_grm(fixture.grm_small_, std::vector<Id>(fixture.ids_.begin(), fixture.ids_.begin() + 12));
    fixture.grm_list_ = (fixture.root_ / "grms.txt").string();
    write_text(fixture.grm_list_, fixture.grm_ + "\n" + fixture.grm_permuted_ + "\n");

    std::string phenotype_text;
    std::string binary_text;
    std::string qcovar_text;
    std::string covar_text;
    std::string qenvir_text;
    std::string envir_text;
    std::string weight_text;
    for (std::size_t i = 0; i < fixture.ids_.size(); i++) {
        const std::string& family = fixture.ids_[i].family_;
        const std::string& individual = fixture.ids_[i].individual_;
        const double value = 0.2 * static_cast<double>(i) - 1.0;
        const int binary = static_cast<int>(i % 3 == 0);
        phenotype_text += family + "\t" + individual + "\t" +
                          std::to_string(value) + "\t" + std::to_string(binary) +
                          "\t" + std::to_string((i + 1) % 2) + "\n";
        binary_text += family + "\t" + individual + "\t" + std::to_string(binary) +
                       "\t" + std::to_string((i + 1) % 2) + "\t" +
                       std::to_string(binary) + "\n";
        qcovar_text += family + "\t" + individual + "\t" +
                       std::to_string(0.5 * static_cast<double>(i)) + "\n";
        covar_text += family + "\t" + individual + "\t" +
                      ((i % 2 == 0) ? "A" : "B") + "\n";
        qenvir_text += family + "\t" + individual + "\t" +
                       std::to_string(0.3 * static_cast<double>(i % 5) + 0.1) + "\n";
        envir_text += family + "\t" + individual + "\t" +
                      std::string(1, static_cast<char>('A' + i % 3)) + "\n";
        weight_text += family + "\t" + individual + "\t" +
                       std::to_string(1.0 + 0.1 * static_cast<double>(i)) + "\n";
    }
    fixture.phenotype_ = (fixture.root_ / "pheno.txt").string();
    fixture.binary_phenotype_ = (fixture.root_ / "binary.txt").string();
    write_text(fixture.phenotype_, phenotype_text);
    write_text(fixture.binary_phenotype_, binary_text);
    fixture.qcovar_ = (fixture.root_ / "qcovar.txt").string();
    fixture.covar_ = (fixture.root_ / "covar.txt").string();
    fixture.qenvir_ = (fixture.root_ / "qenvir.txt").string();
    fixture.envir_ = (fixture.root_ / "envir.txt").string();
    fixture.weight_ = (fixture.root_ / "weight.txt").string();
    write_text(fixture.qcovar_, qcovar_text);
    write_text(fixture.covar_, covar_text);
    write_text(fixture.qenvir_, qenvir_text);
    write_text(fixture.envir_, envir_text);
    write_text(fixture.weight_, weight_text);

    std::string keep_text;
    for (std::size_t i = 0; i + 1 < fixture.ids_.size(); i++) {
        keep_text += fixture.ids_[i].family_ + "\t" + fixture.ids_[i].individual_ + "\n";
    }
    fixture.keep_ = (fixture.root_ / "keep.txt").string();
    write_text(fixture.keep_, keep_text);
    fixture.remove_ = (fixture.root_ / "remove.txt").string();
    write_text(fixture.remove_, fixture.ids_.back().family_ + "\t" +
                                    fixture.ids_.back().individual_ + "\n");
    std::string sex_text;
    for (const Id& id : fixture.ids_) {
        sex_text += id.family_ + "\t" + id.individual_ + "\t1\n";
    }
    fixture.sex_ = (fixture.root_ / "sex.txt").string();
    write_text(fixture.sex_, sex_text);
    return fixture;
}

struct Run {
    std::string console_;
    std::string hsq_;
};

template <typename Runner>
Run capture_run(Runner runner) {
    std::ostringstream captured;
    std::streambuf* saved = std::cout.rdbuf(captured.rdbuf());
    std::cout.setf(std::ios::fmtflags(0), std::ios::floatfield);
    std::cout.precision(6);
    runner();
    std::cout.rdbuf(saved);
    Run run;
    run.console_ = strip_ansi(captured.str());
    return run;
}

// The .hsq parser returns the second column of a row by label.
bool has_row(const std::string& hsq, const std::string& name) {
    std::stringstream stream(hsq);
    std::string line;
    while (std::getline(stream, line)) {
        const std::size_t tab = line.find('\t');
        if (tab != std::string::npos && line.substr(0, tab) == name) return true;
    }
    return false;
}

double row_value(const std::string& hsq, const std::string& name) {
    std::stringstream stream(hsq);
    std::string line;
    while (std::getline(stream, line)) {
        std::vector<std::string> fields;
        std::stringstream line_stream(line);
        std::string field;
        while (std::getline(line_stream, field, '\t')) fields.push_back(field);
        if (!fields.empty() && fields[0] == name && fields.size() > 1) {
            return std::stod(fields[1]);
        }
    }
    return std::nan("");
}

univariate_reml_workflow::Options base_univariate(const Fixture& fixture) {
    univariate_reml_workflow::Options options;
    options.phenotype_file_ = fixture.phenotype_;
    options.selected_trait_ = 1;
    options.max_iterations_ = 2;
    options.force_converge_ = true;
    options.allow_constrained_run_ = true;
    options.fixed_variance_ = true;
    options.no_likelihood_ratio_test_ = true;
    return options;
}

bivariate_reml_workflow::Options base_bivariate(const Fixture& fixture) {
    bivariate_reml_workflow::Options options;
    options.phenotype_file_ = fixture.phenotype_;
    options.selected_trait_ = 1;
    options.second_trait_ = 2;
    options.max_iterations_ = 2;
    options.force_converge_ = true;
    options.allow_constrained_run_ = true;
    options.fixed_variance_ = true;
    return options;
}

bool test_univariate_selections(const Fixture& fixture) {
    univariate_reml_workflow::Options options = base_univariate(fixture);
    options.grm_file_ = fixture.grm_;
    options.quantitative_covariate_file_ = fixture.qcovar_;
    options.covariate_file_ = fixture.covar_;
    options.quantitative_environment_file_ = fixture.qenvir_;
    options.environment_file_ = fixture.envir_;
    options.keep_file_ = fixture.keep_;
    options.remove_file_ = fixture.remove_;
    options.weight_file_ = fixture.weight_;
    options.cutoff_ = 0.9;
    options.prior_variances_ = {0.2, 0.1, 0.1, 0.6};
    options.output_prefix_ = (fixture.root_ / "uni_options").string();
    const Run run = capture_run([&]() { univariate_reml_workflow::run(options); });
    const std::string hsq = read_file(options.output_prefix_ + ".hsq");

    bool ok = true;
    ok = expect_contains(run.console_, "individuals are kept from [", "keep") && ok;
    ok = expect_contains(run.console_, "individuals are removed from [", "remove") &&
         ok;
    ok = expect_contains(run.console_, "Pruning the GRM with a cutoff of 0.9",
                         "prune") &&
         ok;
    ok = expect_contains(run.console_, "individuals are in common in these files.",
                         "common") &&
         ok;
    ok = check(row_value(hsq, "n") == 12.0, "univariate n is not 12") && ok;
    ok = check(has_row(hsq, "V(G)") && has_row(hsq, "V(GxqE)") &&
                   has_row(hsq, "V(GxE)") && has_row(hsq, "V(e)"),
               "univariate environment components are missing") &&
         ok;
    return ok;
}

bool test_univariate_grm_changes(const Fixture& fixture) {
    univariate_reml_workflow::Options options = base_univariate(fixture);
    options.grm_file_ = fixture.grm_;
    options.sex_file_ = fixture.sex_;
    options.adjustment_factor_ = 0.0;
    options.dosage_compensation_ = 1;
    options.prior_variances_ = {0.4, 0.6};
    options.output_prefix_ = (fixture.root_ / "uni_grm_changes").string();
    const Run run = capture_run([&]() { univariate_reml_workflow::run(options); });
    const std::string hsq = read_file(options.output_prefix_ + ".hsq");
    bool ok = true;
    ok = expect_contains(run.console_, "Sex information for ", "sex") && ok;
    ok = expect_contains(run.console_, "Adjusting the GRM for sampling errors",
                         "adjust") &&
         ok;
    ok = expect_contains(run.console_, "full dosage compensation", "dosage") && ok;
    ok = check(row_value(hsq, "n") == 14.0, "GRM-change n is not 14") && ok;
    ok = check(has_row(hsq, "V(G)") && has_row(hsq, "V(e)"),
               "GRM-change components are missing") &&
         ok;
    return ok;
}

bool test_univariate_prevalence_note(const Fixture& fixture) {
    univariate_reml_workflow::Options options = base_univariate(fixture);
    options.grm_file_ = fixture.grm_;
    options.phenotype_file_ = fixture.binary_phenotype_;
    options.selected_trait_ = 1;
    options.prior_variances_ = {0.4, 0.6};
    options.output_prefix_ = (fixture.root_ / "uni_note").string();
    const Run run = capture_run([&]() { univariate_reml_workflow::run(options); });
    bool ok = true;
    ok = expect_contains(
        run.console_,
        "Note: you can specify the disease prevalence by the option --prevalence",
        "prevalence note");
    const std::string hsq = read_file(options.output_prefix_ + ".hsq");
    ok = check(row_value(hsq, "n") == 14.0, "prevalence note n is not 14") && ok;
    ok = check(has_row(hsq, "V(G)/Vp"), "observed-scale h2 is missing") && ok;

    univariate_reml_workflow::Options provided = options;
    provided.prevalence_ = 0.1;
    provided.output_prefix_ = (fixture.root_ / "uni_note_given").string();
    const Run quiet =
        capture_run([&]() { univariate_reml_workflow::run(provided); });
    ok = check(quiet.console_.find("Note: you can specify the disease prevalence") ==
                   std::string::npos,
               "prevalence note printed although --prevalence was given") &&
         ok;
    const std::string provided_hsq = read_file(provided.output_prefix_ + ".hsq");
    ok = check(has_row(provided_hsq, "V(G)/Vp_L"),
               "liability h2 is missing with --prevalence") &&
         ok;
    return ok;
}

bool test_univariate_no_grm(const Fixture& fixture) {
    univariate_reml_workflow::Options options = base_univariate(fixture);
    options.prior_variances_ = {1.0};
    options.output_prefix_ = (fixture.root_ / "uni_no_grm").string();
    const Run run = capture_run([&]() { univariate_reml_workflow::run(options); });
    const std::string hsq = read_file(options.output_prefix_ + ".hsq");
    return check(row_value(hsq, "n") == 14.0, "no-GRM n is not 14") &&
           check(has_row(hsq, "V(e)"), "no-GRM V(e) is missing") &&
           check(!has_row(hsq, "V(G)"), "no-GRM unexpectedly has V(G)");
}

bool test_univariate_multiple_grm(const Fixture& fixture) {
    univariate_reml_workflow::Options options = base_univariate(fixture);
    options.grm_file_ = fixture.grm_list_;
    options.multi_grm_ = true;
    options.sex_file_ = fixture.sex_;
    options.dosage_compensation_ = 0;
    options.unit_diagonal_ = true;
    options.no_likelihood_ratio_test_ = false;
    options.reduced_component_drop_ = {1};
    options.prior_variances_ = {0.2, 0.2, 0.6};
    options.output_prefix_ = (fixture.root_ / "uni_mgrm").string();
    const Run run = capture_run([&]() { univariate_reml_workflow::run(options); });
    const std::string hsq = read_file(options.output_prefix_ + ".hsq");
    bool ok = true;
    ok = expect_contains(run.console_,
                         "GRM file names specified in the file [", "mgrm") &&
         ok;
    ok = expect_contains(run.console_, "Reading the GRM from the 1th file",
                         "mgrm first") &&
         ok;
    ok = expect_contains(run.console_, "no dosage compensation", "mgrm dosage") &&
         ok;
    ok = check(row_value(hsq, "n") == 14.0, "multi-GRM n is not 14") && ok;
    ok = check(has_row(hsq, "V(G1)") && has_row(hsq, "V(G2)") &&
                   has_row(hsq, "V(e)"),
               "multi-GRM components are missing") &&
         ok;
    return ok;
}

bool test_bivariate_selections(const Fixture& fixture) {
    bivariate_reml_workflow::Options options = base_bivariate(fixture);
    options.grm_file_ = fixture.grm_;
    options.quantitative_covariate_file_ = fixture.qcovar_;
    options.covariate_file_ = fixture.covar_;
    options.keep_file_ = fixture.keep_;
    options.remove_file_ = fixture.remove_;
    options.cutoff_ = 0.9;
    options.prior_variances_ = {0.3, 0.25, 0.05, 0.2, 0.2, 0.02};
    options.output_prefix_ = (fixture.root_ / "bivar_options").string();
    const Run run = capture_run([&]() { bivariate_reml_workflow::run(options); });
    const std::string hsq = read_file(options.output_prefix_ + ".hsq");

    bool ok = true;
    ok = expect_contains(run.console_, "individuals are kept from [", "bkeep") && ok;
    ok = expect_contains(run.console_, "individuals are removed from [", "bremove") &&
         ok;
    ok = expect_contains(run.console_, "Pruning the GRM with a cutoff of 0.9",
                         "bprune") &&
         ok;
    ok = check(row_value(hsq, "n") == 24.0, "bivariate n is not 24") && ok;
    ok = check(has_row(hsq, "rG"), "bivariate rG is missing") && ok;
    ok = check(std::fabs(row_value(hsq, "V(G)_tr1") + row_value(hsq, "V(e)_tr1") -
                         row_value(hsq, "Vp_tr1")) < 1e-5,
               "bivariate trait-1 variances do not sum to Vp") &&
         ok;
    return ok;
}

bool test_bivariate_grm_changes(const Fixture& fixture) {
    bivariate_reml_workflow::Options options = base_bivariate(fixture);
    options.grm_file_ = fixture.grm_;
    options.sex_file_ = fixture.sex_;
    options.adjustment_factor_ = 0.0;
    options.dosage_compensation_ = 1;
    options.prior_variances_ = {0.3, 0.25, 0.05, 0.2, 0.2, 0.02};
    options.output_prefix_ = (fixture.root_ / "bivar_grm_changes").string();
    const Run run = capture_run([&]() { bivariate_reml_workflow::run(options); });
    const std::string hsq = read_file(options.output_prefix_ + ".hsq");
    bool ok = true;
    ok = expect_contains(run.console_, "Sex information for ", "bsex") && ok;
    ok = expect_contains(run.console_, "Adjusting the GRM for sampling errors",
                         "badjust") &&
         ok;
    ok = expect_contains(run.console_, "full dosage compensation", "bdosage") && ok;
    ok = check(row_value(hsq, "n") == 28.0, "bivariate GRM-change n is not 28") &&
         ok;
    return ok;
}

bool test_bivariate_prevalence_note(const Fixture& fixture) {
    bivariate_reml_workflow::Options options = base_bivariate(fixture);
    options.grm_file_ = fixture.grm_;
    options.phenotype_file_ = fixture.binary_phenotype_;
    options.prior_variances_ = {0.3, 0.3, 0.05, 0.2, 0.2, 0.02};
    options.output_prefix_ = (fixture.root_ / "bivar_note").string();
    const Run run = capture_run([&]() { bivariate_reml_workflow::run(options); });
    return expect_contains(
        run.console_,
        "Note: we can specify the disease prevalence by the option --prevalence",
        "bivariate prevalence note");
}

bool test_bivariate_multiple_grm(const Fixture& fixture) {
    bivariate_reml_workflow::Options options = base_bivariate(fixture);
    options.grm_file_ = fixture.grm_list_;
    options.multi_grm_ = true;
    options.sex_file_ = fixture.sex_;
    options.dosage_compensation_ = 0;
    options.prior_variances_ = {0.15, 0.12, 0.02, 0.15, 0.12, 0.02, 0.2, 0.2,
                                0.02};
    options.output_prefix_ = (fixture.root_ / "bivar_mgrm").string();
    const Run run = capture_run([&]() { bivariate_reml_workflow::run(options); });
    const std::string hsq = read_file(options.output_prefix_ + ".hsq");
    bool ok = true;
    ok = expect_contains(run.console_,
                         "GRM file names specified in the file [", "bmgrm") &&
         ok;
    ok = expect_contains(run.console_, "no dosage compensation", "bmgrm dosage") &&
         ok;
    ok = check(row_value(hsq, "n") == 28.0, "bivariate multi-GRM n is not 28") &&
         ok;
    ok = check(has_row(hsq, "V(G1)_tr1") && has_row(hsq, "V(G2)_tr1"),
               "bivariate multi-GRM components are missing") &&
         ok;
    return ok;
}

#ifndef _WIN32
struct DeathResult {
    int status_ = 0;
    std::string output_;
};

template <typename Callback>
DeathResult run_child(Callback callback) {
    static int counter = 0;
    const auto stamp = std::chrono::high_resolution_clock::now()
                           .time_since_epoch()
                           .count();
    const std::filesystem::path path =
        std::filesystem::temp_directory_path() /
        ("gcta_reml_workflow_death_" + std::to_string(getpid()) + "_" +
         std::to_string(stamp) + "_" + std::to_string(counter++) + ".out");
    std::cout.flush();
    const pid_t child = fork();
    DeathResult result;
    if (child < 0) {
        result.status_ = -1;
        return result;
    }
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        callback();
        _exit(0);
    }
    if (waitpid(child, &result.status_, 0) != child) result.status_ = -1;
    std::ifstream input(path, std::ios::binary);
    result.output_ = strip_ansi(std::string((std::istreambuf_iterator<char>(input)),
                                            std::istreambuf_iterator<char>()));
    input.close();
    std::error_code error;
    std::filesystem::remove(path, error);
    return result;
}

bool expect_fatal(const DeathResult& death, const std::string& message,
                  const std::string& label) {
    if (!check(WIFEXITED(death.status_) && WEXITSTATUS(death.status_) != 0,
               label + ": child did not exit with a failure (status " +
                   std::to_string(death.status_) + ")\n" + death.output_)) {
        return false;
    }
    if (death.output_.find(message) != std::string::npos) return true;
    std::cerr << label << ": missing [" << message << "]\n"
              << death.output_ << std::endl;
    return false;
}

bool test_missing_keep(const Fixture& fixture) {
    univariate_reml_workflow::Options options = base_univariate(fixture);
    options.grm_file_ = fixture.grm_;
    options.keep_file_ = (fixture.root_ / "does_not_exist.txt").string();
    options.prior_variances_ = {0.4, 0.6};
    options.output_prefix_ = (fixture.root_ / "missing_keep").string();
    const DeathResult death =
        run_child([&]() { univariate_reml_workflow::run(options); });
    return expect_fatal(death, "cannot open the file [", "missing keep");
}

bool test_missing_remove(const Fixture& fixture) {
    univariate_reml_workflow::Options options = base_univariate(fixture);
    options.grm_file_ = fixture.grm_;
    options.remove_file_ = (fixture.root_ / "does_not_exist.txt").string();
    options.prior_variances_ = {0.4, 0.6};
    options.output_prefix_ = (fixture.root_ / "missing_remove").string();
    const DeathResult death =
        run_child([&]() { univariate_reml_workflow::run(options); });
    return expect_fatal(death, "cannot open the file [", "missing remove");
}

bool test_missing_sex(const Fixture& fixture) {
    univariate_reml_workflow::Options options = base_univariate(fixture);
    options.grm_file_ = fixture.grm_;
    options.sex_file_ = (fixture.root_ / "does_not_exist.txt").string();
    options.prior_variances_ = {0.4, 0.6};
    options.output_prefix_ = (fixture.root_ / "missing_sex").string();
    const DeathResult death =
        run_child([&]() { univariate_reml_workflow::run(options); });
    return expect_fatal(death, "cannot open the file [", "missing sex");
}

bool test_duplicate_phenotypes(const Fixture& fixture) {
    std::string duplicate;
    const std::string original = read_file(fixture.phenotype_);
    std::stringstream stream(original);
    std::string line;
    std::getline(stream, line);
    duplicate = line + "\n";
    for (int i = 0; i < 12; i++) {
        std::getline(stream, line);
        duplicate += line + "\n";
    }
    duplicate += "F0\tI0\t0.5\t1\t0\n";
    const std::string path = (fixture.root_ / "duplicate.phen").string();
    write_text(path, duplicate);

    univariate_reml_workflow::Options options = base_univariate(fixture);
    options.phenotype_file_ = path;
    options.prior_variances_ = {1.0};
    options.output_prefix_ = (fixture.root_ / "duplicate").string();
    const DeathResult death =
        run_child([&]() { univariate_reml_workflow::run(options); });
    return expect_fatal(death, "Duplicate individual ID found", "duplicate univariate");
}

bool test_bivariate_duplicate_phenotypes(const Fixture& fixture) {
    std::string duplicate;
    const std::string original = read_file(fixture.phenotype_);
    std::stringstream stream(original);
    std::string line;
    std::getline(stream, line);
    duplicate = line + "\n";
    for (int i = 0; i < 12; i++) {
        std::getline(stream, line);
        duplicate += line + "\n";
    }
    duplicate += "F0\tI0\t0.5\t1\t0\n";
    const std::string path = (fixture.root_ / "bivar_duplicate.phen").string();
    write_text(path, duplicate);

    bivariate_reml_workflow::Options options = base_bivariate(fixture);
    options.phenotype_file_ = path;
    options.prior_variances_ = {0.3, 0.3, 0.05, 0.2, 0.2, 0.02};
    options.output_prefix_ = (fixture.root_ / "bivar_duplicate").string();
    const DeathResult death =
        run_child([&]() { bivariate_reml_workflow::run(options); });
    bool ok = expect_fatal(death, "Duplicate individual ID found",
                           "duplicate bivariate");

    options.grm_file_ = fixture.grm_;
    options.output_prefix_ = (fixture.root_ / "bivar_duplicate_grm").string();
    const DeathResult single_death =
        run_child([&]() { bivariate_reml_workflow::run(options); });
    ok = expect_fatal(single_death, "duplicate or conflicting phenotype records",
                      "duplicate bivariate with GRM") &&
         ok;

    options.grm_file_ = fixture.grm_list_;
    options.multi_grm_ = true;
    options.output_prefix_ = (fixture.root_ / "bivar_duplicate_mgrm").string();
    const DeathResult multi_death =
        run_child([&]() { bivariate_reml_workflow::run(options); });
    ok = expect_fatal(multi_death, "duplicate or conflicting phenotype records",
                      "duplicate bivariate with multiple GRMs") &&
         ok;
    return ok;
}

bool test_bivariate_mismatched_grm(const Fixture& fixture) {
    const std::string list = (fixture.root_ / "mismatch.txt").string();
    write_text(list, fixture.grm_ + "\n" + fixture.grm_small_ + "\n");
    bivariate_reml_workflow::Options options = base_bivariate(fixture);
    options.grm_file_ = list;
    options.multi_grm_ = true;
    options.prior_variances_ = {0.15, 0.12, 0.02, 0.15, 0.12, 0.02, 0.2, 0.2,
                                0.02};
    options.output_prefix_ = (fixture.root_ / "mismatch").string();
    const DeathResult death =
        run_child([&]() { bivariate_reml_workflow::run(options); });
    return expect_fatal(
        death,
        "bivariate REML can't handle multiple GRMs with different sample sizes.",
        "mismatched bivariate GRMs");
}

bool test_bivariate_missing_sex(const Fixture& fixture) {
    bivariate_reml_workflow::Options options = base_bivariate(fixture);
    options.grm_file_ = fixture.grm_;
    options.sex_file_ = (fixture.root_ / "does_not_exist.txt").string();
    options.prior_variances_ = {0.3, 0.3, 0.05, 0.2, 0.2, 0.02};
    options.output_prefix_ = (fixture.root_ / "bivar_missing_sex").string();
    const DeathResult death =
        run_child([&]() { bivariate_reml_workflow::run(options); });
    return expect_fatal(death, "cannot open the file [", "bivariate missing sex");
}
#endif

} // namespace

int main() {
    const Fixture fixture = make_fixture();
    if (!check(fixture.directory_.valid(), "could not create the temporary directory")) {
        return 1;
    }

    bool passed = true;
    if (!test_univariate_selections(fixture)) passed = false;
    if (!test_univariate_grm_changes(fixture)) passed = false;
    if (!test_univariate_prevalence_note(fixture)) passed = false;
    if (!test_univariate_no_grm(fixture)) passed = false;
    if (!test_univariate_multiple_grm(fixture)) passed = false;
    if (!test_bivariate_selections(fixture)) passed = false;
    if (!test_bivariate_grm_changes(fixture)) passed = false;
    if (!test_bivariate_prevalence_note(fixture)) passed = false;
    if (!test_bivariate_multiple_grm(fixture)) passed = false;
#ifndef _WIN32
    if (!test_missing_keep(fixture)) passed = false;
    if (!test_missing_remove(fixture)) passed = false;
    if (!test_missing_sex(fixture)) passed = false;
    if (!test_duplicate_phenotypes(fixture)) passed = false;
    if (!test_bivariate_duplicate_phenotypes(fixture)) passed = false;
    if (!test_bivariate_mismatched_grm(fixture)) passed = false;
    if (!test_bivariate_missing_sex(fixture)) passed = false;
#endif
    return passed ? 0 : 1;
}
