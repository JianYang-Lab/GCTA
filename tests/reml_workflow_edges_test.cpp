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

std::string stripAnsi(std::string text) {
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

bool expectContains(const std::string& console, const std::string& text,
                    const std::string& label) {
    if (console.find(text) != std::string::npos) return true;
    std::cerr << label << ": console does not contain [" << text << "]\n"
              << console << std::endl;
    return false;
}

long processId() {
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
        path = std::filesystem::temp_directory_path() /
               ("gcta_reml_workflow_edges_" + std::to_string(stamp) + "_" +
                std::to_string(processId()));
        std::filesystem::create_directories(path);
    }
    ~TempDirectory() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
    bool valid() const {
        return std::filesystem::is_directory(path);
    }

    std::filesystem::path path;
};

std::string readFile(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(input)),
                       std::istreambuf_iterator<char>());
}

void writeText(const std::filesystem::path& path, const std::string& text) {
    std::ofstream output(path, std::ios::binary);
    output << text;
}

struct Id {
    std::string family;
    std::string individual;
};

std::vector<Id> makeIds(int count) {
    std::vector<Id> ids;
    for (int i = 0; i < count; i++) {
        ids.push_back({"F" + std::to_string(i / 4), "I" + std::to_string(i)});
    }
    return ids;
}

// Lower-triangle binary GRM with a unit diagonal. The first off-diagonal pair
// is set to 0.99 so a 0.9 cutoff prunes one sample; every other pair is 0.5.
void writeGrm(const std::string& prefix, const std::vector<Id>& ids) {
    std::ofstream idFile(prefix + ".grm.id");
    for (const Id& id : ids) {
        idFile << id.family << "\t" << id.individual << "\n";
    }
    idFile.close();

    const int count = static_cast<int>(ids.size());
    std::ofstream matrixFile(prefix + ".grm.bin", std::ios::binary);
    for (int i = 0; i < count; i++) {
        for (int j = 0; j <= i; j++) {
            float value = static_cast<float>(0.02 + 0.01 * ((3 * i + 7 * j) % 5));
            if (i == j) value = static_cast<float>(1.0 + 0.05 * (i % 4));
            if ((i == 11 && j == 12) || (i == 12 && j == 11)) value = 0.99f;
            matrixFile.write(reinterpret_cast<const char*>(&value), sizeof(float));
        }
    }
    matrixFile.close();

    std::ofstream countFile(prefix + ".grm.N.bin", std::ios::binary);
    for (int i = 0; i < count; i++) {
        for (int j = 0; j <= i; j++) {
            float value = static_cast<float>(i == 12 ? 100.0 : 1000000.0 + (i % 3));
            countFile.write(reinterpret_cast<const char*>(&value), sizeof(float));
        }
    }
}

struct Fixture {
    TempDirectory directory;
    std::filesystem::path root;
    std::vector<Id> ids;
    std::string grm;
    std::string grmPermuted;
    std::string grmSmall;
    std::string grmList;
    std::string phenotype;
    std::string binaryPhenotype;
    std::string qcovar;
    std::string covar;
    std::string qenvir;
    std::string envir;
    std::string weight;
    std::string keep;
    std::string remove;
    std::string sex;
};

Fixture makeFixture() {
    Fixture fixture;
    fixture.root = fixture.directory.path;
    fixture.ids = makeIds(14);
    fixture.grm = (fixture.root / "shared").string();
    writeGrm(fixture.grm, fixture.ids);

    // The same GRM with its IDs in reverse order exercises the legacy ID
    // matching of the multiple-GRM path.
    const std::string permutedDirectory = (fixture.root / "permuted").string();
    std::filesystem::create_directories(permutedDirectory);
    fixture.grmPermuted = permutedDirectory;
    {
        std::vector<Id> reversed(fixture.ids.rbegin(), fixture.ids.rend());
        writeGrm(fixture.grmPermuted, reversed);
    }
    fixture.grmSmall = (fixture.root / "small").string();
    writeGrm(fixture.grmSmall, std::vector<Id>(fixture.ids.begin(), fixture.ids.begin() + 12));
    fixture.grmList = (fixture.root / "grms.txt").string();
    writeText(fixture.grmList, fixture.grm + "\n" + fixture.grmPermuted + "\n");

    std::string phenotypeText;
    std::string binaryText;
    std::string qcovarText;
    std::string covarText;
    std::string qenvirText;
    std::string envirText;
    std::string weightText;
    for (std::size_t i = 0; i < fixture.ids.size(); i++) {
        const std::string& family = fixture.ids[i].family;
        const std::string& individual = fixture.ids[i].individual;
        const double value = 0.2 * static_cast<double>(i) - 1.0;
        const int binary = static_cast<int>(i % 3 == 0);
        phenotypeText += family + "\t" + individual + "\t" +
                         std::to_string(value) + "\t" + std::to_string(binary) +
                         "\t" + std::to_string((i + 1) % 2) + "\n";
        binaryText += family + "\t" + individual + "\t" + std::to_string(binary) +
                      "\t" + std::to_string((i + 1) % 2) + "\t" +
                      std::to_string(binary) + "\n";
        qcovarText += family + "\t" + individual + "\t" +
                      std::to_string(0.5 * static_cast<double>(i)) + "\n";
        covarText += family + "\t" + individual + "\t" +
                     ((i % 2 == 0) ? "A" : "B") + "\n";
        qenvirText += family + "\t" + individual + "\t" +
                      std::to_string(0.3 * static_cast<double>(i % 5) + 0.1) + "\n";
        envirText += family + "\t" + individual + "\t" +
                     std::string(1, static_cast<char>('A' + i % 3)) + "\n";
        weightText += family + "\t" + individual + "\t" +
                      std::to_string(1.0 + 0.1 * static_cast<double>(i)) + "\n";
    }
    fixture.phenotype = (fixture.root / "pheno.txt").string();
    fixture.binaryPhenotype = (fixture.root / "binary.txt").string();
    writeText(fixture.phenotype, phenotypeText);
    writeText(fixture.binaryPhenotype, binaryText);
    fixture.qcovar = (fixture.root / "qcovar.txt").string();
    fixture.covar = (fixture.root / "covar.txt").string();
    fixture.qenvir = (fixture.root / "qenvir.txt").string();
    fixture.envir = (fixture.root / "envir.txt").string();
    fixture.weight = (fixture.root / "weight.txt").string();
    writeText(fixture.qcovar, qcovarText);
    writeText(fixture.covar, covarText);
    writeText(fixture.qenvir, qenvirText);
    writeText(fixture.envir, envirText);
    writeText(fixture.weight, weightText);

    std::string keepText;
    for (std::size_t i = 0; i + 1 < fixture.ids.size(); i++) {
        keepText += fixture.ids[i].family + "\t" + fixture.ids[i].individual + "\n";
    }
    fixture.keep = (fixture.root / "keep.txt").string();
    writeText(fixture.keep, keepText);
    fixture.remove = (fixture.root / "remove.txt").string();
    writeText(fixture.remove, fixture.ids.back().family + "\t" +
                                  fixture.ids.back().individual + "\n");
    std::string sexText;
    for (const Id& id : fixture.ids) {
        sexText += id.family + "\t" + id.individual + "\t1\n";
    }
    fixture.sex = (fixture.root / "sex.txt").string();
    writeText(fixture.sex, sexText);
    return fixture;
}

struct Run {
    std::string console;
    std::string hsq;
};

template <typename Runner>
Run captureRun(Runner runner) {
    std::ostringstream captured;
    std::streambuf* saved = std::cout.rdbuf(captured.rdbuf());
    std::cout.setf(std::ios::fmtflags(0), std::ios::floatfield);
    std::cout.precision(6);
    runner();
    std::cout.rdbuf(saved);
    Run run;
    run.console = stripAnsi(captured.str());
    return run;
}

// The .hsq parser returns the second column of a row by label.
bool hasRow(const std::string& hsq, const std::string& name) {
    std::stringstream stream(hsq);
    std::string line;
    while (std::getline(stream, line)) {
        const std::size_t tab = line.find('\t');
        if (tab != std::string::npos && line.substr(0, tab) == name) return true;
    }
    return false;
}

double rowValue(const std::string& hsq, const std::string& name) {
    std::stringstream stream(hsq);
    std::string line;
    while (std::getline(stream, line)) {
        std::vector<std::string> fields;
        std::stringstream lineStream(line);
        std::string field;
        while (std::getline(lineStream, field, '\t')) fields.push_back(field);
        if (!fields.empty() && fields[0] == name && fields.size() > 1) {
            return std::stod(fields[1]);
        }
    }
    return std::nan("");
}

UnivariateREMLWorkflow::Options baseUnivariate(const Fixture& fixture) {
    UnivariateREMLWorkflow::Options options;
    options.phenotypeFile = fixture.phenotype;
    options.selectedTrait = 1;
    options.maxIterations = 2;
    options.forceConverge = true;
    options.allowConstrainedRun = true;
    options.fixedVariance = true;
    options.noLikelihoodRatioTest = true;
    return options;
}

BivariateREMLWorkflow::Options baseBivariate(const Fixture& fixture) {
    BivariateREMLWorkflow::Options options;
    options.phenotypeFile = fixture.phenotype;
    options.selectedTrait = 1;
    options.secondTrait = 2;
    options.maxIterations = 2;
    options.forceConverge = true;
    options.allowConstrainedRun = true;
    options.fixedVariance = true;
    return options;
}

bool testUnivariateSelections(const Fixture& fixture) {
    UnivariateREMLWorkflow::Options options = baseUnivariate(fixture);
    options.grmFile = fixture.grm;
    options.quantitativeCovariateFile = fixture.qcovar;
    options.covariateFile = fixture.covar;
    options.quantitativeEnvironmentFile = fixture.qenvir;
    options.environmentFile = fixture.envir;
    options.keepFile = fixture.keep;
    options.removeFile = fixture.remove;
    options.weightFile = fixture.weight;
    options.cutoff = 0.9;
    options.priorVariances = {0.2, 0.1, 0.1, 0.6};
    options.outputPrefix = (fixture.root / "uni_options").string();
    const Run run = captureRun([&]() { UnivariateREMLWorkflow::run(options); });
    const std::string hsq = readFile(options.outputPrefix + ".hsq");

    bool ok = true;
    ok = expectContains(run.console, "individuals are kept from [", "keep") && ok;
    ok = expectContains(run.console, "individuals are removed from [", "remove") &&
         ok;
    ok = expectContains(run.console, "Pruning the GRM with a cutoff of 0.9",
                        "prune") &&
         ok;
    ok = expectContains(run.console, "individuals are in common in these files.",
                        "common") &&
         ok;
    ok = check(rowValue(hsq, "n") == 12.0, "univariate n is not 12") && ok;
    ok = check(hasRow(hsq, "V(G)") && hasRow(hsq, "V(GxqE)") &&
                   hasRow(hsq, "V(GxE)") && hasRow(hsq, "V(e)"),
               "univariate environment components are missing") &&
         ok;
    return ok;
}

bool testUnivariateGrmChanges(const Fixture& fixture) {
    UnivariateREMLWorkflow::Options options = baseUnivariate(fixture);
    options.grmFile = fixture.grm;
    options.sexFile = fixture.sex;
    options.adjustmentFactor = 0.0;
    options.dosageCompensation = 1;
    options.priorVariances = {0.4, 0.6};
    options.outputPrefix = (fixture.root / "uni_grm_changes").string();
    const Run run = captureRun([&]() { UnivariateREMLWorkflow::run(options); });
    const std::string hsq = readFile(options.outputPrefix + ".hsq");
    bool ok = true;
    ok = expectContains(run.console, "Sex information for ", "sex") && ok;
    ok = expectContains(run.console, "Adjusting the GRM for sampling errors",
                        "adjust") &&
         ok;
    ok = expectContains(run.console, "full dosage compensation", "dosage") && ok;
    ok = check(rowValue(hsq, "n") == 14.0, "GRM-change n is not 14") && ok;
    ok = check(hasRow(hsq, "V(G)") && hasRow(hsq, "V(e)"),
               "GRM-change components are missing") &&
         ok;
    return ok;
}

bool testUnivariatePrevalenceNote(const Fixture& fixture) {
    UnivariateREMLWorkflow::Options options = baseUnivariate(fixture);
    options.grmFile = fixture.grm;
    options.phenotypeFile = fixture.binaryPhenotype;
    options.selectedTrait = 1;
    options.priorVariances = {0.4, 0.6};
    options.outputPrefix = (fixture.root / "uni_note").string();
    const Run run = captureRun([&]() { UnivariateREMLWorkflow::run(options); });
    bool ok = true;
    ok = expectContains(
        run.console,
        "Note: you can specify the disease prevalence by the option --prevalence",
        "prevalence note");
    const std::string hsq = readFile(options.outputPrefix + ".hsq");
    ok = check(rowValue(hsq, "n") == 14.0, "prevalence note n is not 14") && ok;
    ok = check(hasRow(hsq, "V(G)/Vp"), "observed-scale h2 is missing") && ok;

    UnivariateREMLWorkflow::Options provided = options;
    provided.prevalence = 0.1;
    provided.outputPrefix = (fixture.root / "uni_note_given").string();
    const Run quiet =
        captureRun([&]() { UnivariateREMLWorkflow::run(provided); });
    ok = check(quiet.console.find("Note: you can specify the disease prevalence") ==
                   std::string::npos,
               "prevalence note printed although --prevalence was given") &&
         ok;
    const std::string providedHsq = readFile(provided.outputPrefix + ".hsq");
    ok = check(hasRow(providedHsq, "V(G)/Vp_L"),
               "liability h2 is missing with --prevalence") &&
         ok;
    return ok;
}

bool testUnivariateNoGrm(const Fixture& fixture) {
    UnivariateREMLWorkflow::Options options = baseUnivariate(fixture);
    options.priorVariances = {1.0};
    options.outputPrefix = (fixture.root / "uni_no_grm").string();
    const Run run = captureRun([&]() { UnivariateREMLWorkflow::run(options); });
    const std::string hsq = readFile(options.outputPrefix + ".hsq");
    return check(rowValue(hsq, "n") == 14.0, "no-GRM n is not 14") &&
           check(hasRow(hsq, "V(e)"), "no-GRM V(e) is missing") &&
           check(!hasRow(hsq, "V(G)"), "no-GRM unexpectedly has V(G)");
}

bool testUnivariateMultipleGrm(const Fixture& fixture) {
    UnivariateREMLWorkflow::Options options = baseUnivariate(fixture);
    options.grmFile = fixture.grmList;
    options.multiGrm = true;
    options.sexFile = fixture.sex;
    options.dosageCompensation = 0;
    options.unitDiagonal = true;
    options.noLikelihoodRatioTest = false;
    options.reducedComponentDrop = {1};
    options.priorVariances = {0.2, 0.2, 0.6};
    options.outputPrefix = (fixture.root / "uni_mgrm").string();
    const Run run = captureRun([&]() { UnivariateREMLWorkflow::run(options); });
    const std::string hsq = readFile(options.outputPrefix + ".hsq");
    bool ok = true;
    ok = expectContains(run.console,
                        "GRM file names specified in the file [", "mgrm") &&
         ok;
    ok = expectContains(run.console, "Reading the GRM from the 1th file",
                        "mgrm first") &&
         ok;
    ok = expectContains(run.console, "no dosage compensation", "mgrm dosage") &&
         ok;
    ok = check(rowValue(hsq, "n") == 14.0, "multi-GRM n is not 14") && ok;
    ok = check(hasRow(hsq, "V(G1)") && hasRow(hsq, "V(G2)") &&
                   hasRow(hsq, "V(e)"),
               "multi-GRM components are missing") &&
         ok;
    return ok;
}

bool testBivariateSelections(const Fixture& fixture) {
    BivariateREMLWorkflow::Options options = baseBivariate(fixture);
    options.grmFile = fixture.grm;
    options.quantitativeCovariateFile = fixture.qcovar;
    options.covariateFile = fixture.covar;
    options.keepFile = fixture.keep;
    options.removeFile = fixture.remove;
    options.cutoff = 0.9;
    options.priorVariances = {0.3, 0.25, 0.05, 0.2, 0.2, 0.02};
    options.outputPrefix = (fixture.root / "bivar_options").string();
    const Run run = captureRun([&]() { BivariateREMLWorkflow::run(options); });
    const std::string hsq = readFile(options.outputPrefix + ".hsq");

    bool ok = true;
    ok = expectContains(run.console, "individuals are kept from [", "bkeep") && ok;
    ok = expectContains(run.console, "individuals are removed from [", "bremove") &&
         ok;
    ok = expectContains(run.console, "Pruning the GRM with a cutoff of 0.9",
                        "bprune") &&
         ok;
    ok = check(rowValue(hsq, "n") == 24.0, "bivariate n is not 24") && ok;
    ok = check(hasRow(hsq, "rG"), "bivariate rG is missing") && ok;
    ok = check(std::fabs(rowValue(hsq, "V(G)_tr1") + rowValue(hsq, "V(e)_tr1") -
                         rowValue(hsq, "Vp_tr1")) < 1e-5,
               "bivariate trait-1 variances do not sum to Vp") &&
         ok;
    return ok;
}

bool testBivariateGrmChanges(const Fixture& fixture) {
    BivariateREMLWorkflow::Options options = baseBivariate(fixture);
    options.grmFile = fixture.grm;
    options.sexFile = fixture.sex;
    options.adjustmentFactor = 0.0;
    options.dosageCompensation = 1;
    options.priorVariances = {0.3, 0.25, 0.05, 0.2, 0.2, 0.02};
    options.outputPrefix = (fixture.root / "bivar_grm_changes").string();
    const Run run = captureRun([&]() { BivariateREMLWorkflow::run(options); });
    const std::string hsq = readFile(options.outputPrefix + ".hsq");
    bool ok = true;
    ok = expectContains(run.console, "Sex information for ", "bsex") && ok;
    ok = expectContains(run.console, "Adjusting the GRM for sampling errors",
                        "badjust") &&
         ok;
    ok = expectContains(run.console, "full dosage compensation", "bdosage") && ok;
    ok = check(rowValue(hsq, "n") == 28.0, "bivariate GRM-change n is not 28") &&
         ok;
    return ok;
}

bool testBivariatePrevalenceNote(const Fixture& fixture) {
    BivariateREMLWorkflow::Options options = baseBivariate(fixture);
    options.grmFile = fixture.grm;
    options.phenotypeFile = fixture.binaryPhenotype;
    options.priorVariances = {0.3, 0.3, 0.05, 0.2, 0.2, 0.02};
    options.outputPrefix = (fixture.root / "bivar_note").string();
    const Run run = captureRun([&]() { BivariateREMLWorkflow::run(options); });
    return expectContains(
        run.console,
        "Note: we can specify the disease prevalence by the option --reml-bivar-prevalence",
        "bivariate prevalence note");
}

bool testBivariateMultipleGrm(const Fixture& fixture) {
    BivariateREMLWorkflow::Options options = baseBivariate(fixture);
    options.grmFile = fixture.grmList;
    options.multiGrm = true;
    options.sexFile = fixture.sex;
    options.dosageCompensation = 0;
    options.priorVariances = {0.15, 0.12, 0.02, 0.15, 0.12, 0.02, 0.2, 0.2,
                              0.02};
    options.outputPrefix = (fixture.root / "bivar_mgrm").string();
    const Run run = captureRun([&]() { BivariateREMLWorkflow::run(options); });
    const std::string hsq = readFile(options.outputPrefix + ".hsq");
    bool ok = true;
    ok = expectContains(run.console,
                        "GRM file names specified in the file [", "bmgrm") &&
         ok;
    ok = expectContains(run.console, "no dosage compensation", "bmgrm dosage") &&
         ok;
    ok = check(rowValue(hsq, "n") == 28.0, "bivariate multi-GRM n is not 28") &&
         ok;
    ok = check(hasRow(hsq, "V(G1)_tr1") && hasRow(hsq, "V(G2)_tr1"),
               "bivariate multi-GRM components are missing") &&
         ok;
    return ok;
}

#ifndef _WIN32
struct DeathResult {
    int status = 0;
    std::string output;
};

template <typename Callback>
DeathResult runChild(Callback callback) {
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
        result.status = -1;
        return result;
    }
    if (child == 0) {
        if (!freopen(path.c_str(), "w", stdout)) _exit(2);
        callback();
        _exit(0);
    }
    if (waitpid(child, &result.status, 0) != child) result.status = -1;
    std::ifstream input(path, std::ios::binary);
    result.output = stripAnsi(std::string((std::istreambuf_iterator<char>(input)),
                                          std::istreambuf_iterator<char>()));
    input.close();
    std::error_code error;
    std::filesystem::remove(path, error);
    return result;
}

bool expectFatal(const DeathResult& death, const std::string& message,
                 const std::string& label) {
    if (!check(WIFEXITED(death.status) && WEXITSTATUS(death.status) != 0,
               label + ": child did not exit with a failure (status " +
                   std::to_string(death.status) + ")\n" + death.output)) {
        return false;
    }
    if (death.output.find(message) != std::string::npos) return true;
    std::cerr << label << ": missing [" << message << "]\n"
              << death.output << std::endl;
    return false;
}

bool testMissingKeep(const Fixture& fixture) {
    UnivariateREMLWorkflow::Options options = baseUnivariate(fixture);
    options.grmFile = fixture.grm;
    options.keepFile = (fixture.root / "does_not_exist.txt").string();
    options.priorVariances = {0.4, 0.6};
    options.outputPrefix = (fixture.root / "missing_keep").string();
    const DeathResult death =
        runChild([&]() { UnivariateREMLWorkflow::run(options); });
    return expectFatal(death, "cannot open the file [", "missing keep");
}

bool testMissingRemove(const Fixture& fixture) {
    UnivariateREMLWorkflow::Options options = baseUnivariate(fixture);
    options.grmFile = fixture.grm;
    options.removeFile = (fixture.root / "does_not_exist.txt").string();
    options.priorVariances = {0.4, 0.6};
    options.outputPrefix = (fixture.root / "missing_remove").string();
    const DeathResult death =
        runChild([&]() { UnivariateREMLWorkflow::run(options); });
    return expectFatal(death, "cannot open the file [", "missing remove");
}

bool testMissingSex(const Fixture& fixture) {
    UnivariateREMLWorkflow::Options options = baseUnivariate(fixture);
    options.grmFile = fixture.grm;
    options.sexFile = (fixture.root / "does_not_exist.txt").string();
    options.priorVariances = {0.4, 0.6};
    options.outputPrefix = (fixture.root / "missing_sex").string();
    const DeathResult death =
        runChild([&]() { UnivariateREMLWorkflow::run(options); });
    return expectFatal(death, "cannot open the file [", "missing sex");
}

bool testDuplicatePhenotypes(const Fixture& fixture) {
    std::string duplicate;
    const std::string original = readFile(fixture.phenotype);
    std::stringstream stream(original);
    std::string line;
    std::getline(stream, line);
    duplicate = line + "\n";
    for (int i = 0; i < 12; i++) {
        std::getline(stream, line);
        duplicate += line + "\n";
    }
    duplicate += "F0\tI0\t0.5\t1\t0\n";
    const std::string path = (fixture.root / "duplicate.phen").string();
    writeText(path, duplicate);

    UnivariateREMLWorkflow::Options options = baseUnivariate(fixture);
    options.phenotypeFile = path;
    options.priorVariances = {1.0};
    options.outputPrefix = (fixture.root / "duplicate").string();
    const DeathResult death =
        runChild([&]() { UnivariateREMLWorkflow::run(options); });
    return expectFatal(death, "Duplicate individual ID found", "duplicate univariate");
}

bool testBivariateDuplicatePhenotypes(const Fixture& fixture) {
    std::string duplicate;
    const std::string original = readFile(fixture.phenotype);
    std::stringstream stream(original);
    std::string line;
    std::getline(stream, line);
    duplicate = line + "\n";
    for (int i = 0; i < 12; i++) {
        std::getline(stream, line);
        duplicate += line + "\n";
    }
    duplicate += "F0\tI0\t0.5\t1\t0\n";
    const std::string path = (fixture.root / "bivar_duplicate.phen").string();
    writeText(path, duplicate);

    BivariateREMLWorkflow::Options options = baseBivariate(fixture);
    options.phenotypeFile = path;
    options.priorVariances = {0.3, 0.3, 0.05, 0.2, 0.2, 0.02};
    options.outputPrefix = (fixture.root / "bivar_duplicate").string();
    const DeathResult death =
        runChild([&]() { BivariateREMLWorkflow::run(options); });
    return expectFatal(death, "Duplicate individual ID found",
                       "duplicate bivariate");
}

bool testBivariateMismatchedGrm(const Fixture& fixture) {
    const std::string list = (fixture.root / "mismatch.txt").string();
    writeText(list, fixture.grm + "\n" + fixture.grmSmall + "\n");
    BivariateREMLWorkflow::Options options = baseBivariate(fixture);
    options.grmFile = list;
    options.multiGrm = true;
    options.priorVariances = {0.15, 0.12, 0.02, 0.15, 0.12, 0.02, 0.2, 0.2,
                              0.02};
    options.outputPrefix = (fixture.root / "mismatch").string();
    const DeathResult death =
        runChild([&]() { BivariateREMLWorkflow::run(options); });
    return expectFatal(
        death,
        "bivariate REML can't handle multiple GRMs with different sample sizes.",
        "mismatched bivariate GRMs");
}

bool testBivariateMissingSex(const Fixture& fixture) {
    BivariateREMLWorkflow::Options options = baseBivariate(fixture);
    options.grmFile = fixture.grm;
    options.sexFile = (fixture.root / "does_not_exist.txt").string();
    options.priorVariances = {0.3, 0.3, 0.05, 0.2, 0.2, 0.02};
    options.outputPrefix = (fixture.root / "bivar_missing_sex").string();
    const DeathResult death =
        runChild([&]() { BivariateREMLWorkflow::run(options); });
    return expectFatal(death, "cannot open the file [", "bivariate missing sex");
}
#endif

} // namespace

int main() {
    const Fixture fixture = makeFixture();
    if (!check(fixture.directory.valid(), "could not create the temporary directory")) {
        return 1;
    }

    bool passed = true;
    if (!testUnivariateSelections(fixture)) passed = false;
    if (!testUnivariateGrmChanges(fixture)) passed = false;
    if (!testUnivariatePrevalenceNote(fixture)) passed = false;
    if (!testUnivariateNoGrm(fixture)) passed = false;
    if (!testUnivariateMultipleGrm(fixture)) passed = false;
    if (!testBivariateSelections(fixture)) passed = false;
    if (!testBivariateGrmChanges(fixture)) passed = false;
    if (!testBivariatePrevalenceNote(fixture)) passed = false;
    if (!testBivariateMultipleGrm(fixture)) passed = false;
#ifndef _WIN32
    if (!testMissingKeep(fixture)) passed = false;
    if (!testMissingRemove(fixture)) passed = false;
    if (!testMissingSex(fixture)) passed = false;
    if (!testDuplicatePhenotypes(fixture)) passed = false;
    if (!testBivariateDuplicatePhenotypes(fixture)) passed = false;
    if (!testBivariateMismatchedGrm(fixture)) passed = false;
    if (!testBivariateMissingSex(fixture)) passed = false;
#endif
    return passed ? 0 : 1;
}
