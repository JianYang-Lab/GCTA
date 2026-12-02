#include "cli/Subcommand.h"

#include <iostream>
#include <string>
#include <vector>

namespace {

int failures = 0;

bool check(bool condition, const std::string& message) {
    if (condition) return true;
    std::cerr << "FAIL: " << message << std::endl;
    ++failures;
    return false;
}

std::vector<char*> makeArgv(std::vector<std::string>& tokens) {
    std::vector<char*> argv;
    argv.reserve(tokens.size());
    for (std::string& token : tokens) {
        argv.push_back(token.data());
    }
    return argv;
}

void expectSuccess(const std::string& label,
                   const std::vector<std::string>& input,
                   const std::vector<std::string>& expected) {
    std::vector<std::string> tokens = input;
    std::vector<char*> argv = makeArgv(tokens);
    std::vector<std::string> arguments;
    std::string error;
    const bool translated = cli::translateSubcommand(
        static_cast<int>(argv.size()), argv.data(), arguments, error);
    if (!check(translated, label + " unexpectedly failed: " + error)) return;
    check(error.empty(), label + " returned an error: " + error);
    check(arguments == expected, label + " produced the wrong arguments");
}

void expectError(const std::string& label,
                 const std::vector<std::string>& input,
                 const std::string& expected) {
    std::vector<std::string> tokens = input;
    std::vector<char*> argv = makeArgv(tokens);
    std::vector<std::string> arguments;
    std::string error;
    const bool translated = cli::translateSubcommand(
        static_cast<int>(argv.size()), argv.data(), arguments, error);
    if (!check(!translated, label + " unexpectedly succeeded")) return;
    check(error == expected,
          label + " produced \"" + error + "\", expected \"" + expected + "\"");
}

} // namespace

int main() {
    expectSuccess("no command", {"gcta64"}, {});
    expectSuccess("raw flag", {"gcta64", "--make-grm", "--bfile", "data"}, {});
    expectSuccess("unknown command", {"gcta64", "freq", "--bfile", "data"}, {});

    expectSuccess("make-grm mapping",
                  {"gcta64", "make-grm", "--bfile", "data", "--out", "out",
                   "--thread-num", "4"},
                  {"gcta64", "--make-grm", "--bfile", "data", "--out", "out",
                   "--thread-num", "4"});
    expectSuccess("greml mapping",
                  {"gcta64", "greml", "--grm", "g", "--pheno", "p",
                   "--reml-priors", "0.5", "0.5", "--reml-maxit", "100",
                   "--out", "out"},
                  {"gcta64", "--reml", "--grm", "g", "--pheno", "p",
                   "--reml-priors", "0.5", "0.5", "--reml-maxit", "100",
                   "--out", "out"});
    expectSuccess("mlma mapping",
                  {"gcta64", "mlma", "--bfile", "data", "--pheno", "p",
                   "--mlma-loco", "--out", "out"},
                  {"gcta64", "--mlma", "--bfile", "data", "--pheno", "p",
                   "--mlma-loco", "--out", "out"});

    expectSuccess("cojo select mapping",
                  {"gcta64", "cojo", "select", "--bfile", "data",
                   "--cojo-file", "meta", "--cojo-p", "0.05", "--out", "out"},
                  {"gcta64", "--cojo-slct", "--bfile", "data",
                   "--cojo-file", "meta", "--cojo-p", "0.05", "--out", "out"});
    expectSuccess("cojo joint mapping",
                  {"gcta64", "cojo", "joint", "--bfile", "data",
                   "--cojo-file", "meta", "--out", "out"},
                  {"gcta64", "--cojo-joint", "--bfile", "data",
                   "--cojo-file", "meta", "--out", "out"});
    expectSuccess("cojo cond mapping",
                  {"gcta64", "cojo", "cond", "given.txt", "--bfile", "data",
                   "--cojo-file", "meta", "--out", "out"},
                  {"gcta64", "--cojo-cond", "given.txt", "--bfile", "data",
                   "--cojo-file", "meta", "--out", "out"});
    expectSuccess("cojo sblup mapping",
                  {"gcta64", "cojo", "sblup", "100", "--bfile", "data",
                   "--cojo-file", "meta", "--out", "out"},
                  {"gcta64", "--cojo-sblup", "100", "--bfile", "data",
                   "--cojo-file", "meta", "--out", "out"});

    expectSuccess("fastbat gene mapping",
                  {"gcta64", "fastbat", "gene", "meta", "genes.txt",
                   "--bfile", "data", "--fastBAT-wind", "0", "--out", "out"},
                  {"gcta64", "--fastBAT", "meta", "--fastBAT-gene-list",
                   "genes.txt", "--bfile", "data", "--fastBAT-wind", "0",
                   "--out", "out"});
    expectSuccess("fastbat set mapping",
                  {"gcta64", "fastbat", "set", "meta", "sets.txt",
                   "--bfile", "data", "--fastBAT-write-snpset", "--out", "out"},
                  {"gcta64", "--fastBAT", "meta", "--fastBAT-set-list",
                   "sets.txt", "--bfile", "data", "--fastBAT-write-snpset",
                   "--out", "out"});
    expectSuccess("fastbat segment size",
                  {"gcta64", "fastbat", "segment", "meta", "10", "--bfile",
                   "data", "--out", "out"},
                  {"gcta64", "--fastBAT", "meta", "--fastBAT-seg", "10",
                   "--bfile", "data", "--out", "out"});
    expectSuccess("fastbat segment default size",
                  {"gcta64", "fastbat", "segment", "meta", "--bfile", "data",
                   "--out", "out"},
                  {"gcta64", "--fastBAT", "meta", "--fastBAT-seg", "--bfile",
                   "data", "--out", "out"});
    expectSuccess("fastbat segment only summary",
                  {"gcta64", "fastbat", "segment", "meta"},
                  {"gcta64", "--fastBAT", "meta", "--fastBAT-seg"});

    expectError("make-grm positional", {"gcta64", "make-grm", "stray"},
                "make-grm does not take positional arguments");
    expectError("make-grm trailing positional",
                {"gcta64", "make-grm", "--bfile", "data", "stray"},
                "make-grm does not take positional arguments");
    expectError("greml positional", {"gcta64", "greml", "stray"},
                "greml does not take positional arguments");
    expectError("mlma positional", {"gcta64", "mlma", "stray"},
                "mlma does not take positional arguments");
    expectError("make-grm sentinel is positional",
                {"gcta64", "make-grm", "gcta"},
                "make-grm does not take positional arguments");

    expectError("cojo missing subcommand", {"gcta64", "cojo"},
                "cojo requires a subcommand: select, joint, cond <snplist> or sblup <lambda>");
    expectError("cojo subcommand is an option",
                {"gcta64", "cojo", "--bfile", "data"},
                "cojo requires a subcommand: select, joint, cond <snplist> or sblup <lambda>");
    expectError("cojo unknown subcommand", {"gcta64", "cojo", "explode"},
                "unknown cojo subcommand 'explode'");
    expectError("cojo select positional",
                {"gcta64", "cojo", "select", "stray"},
                "cojo select does not take positional arguments");
    expectError("cojo joint positional",
                {"gcta64", "cojo", "joint", "stray"},
                "cojo joint does not take positional arguments");
    expectError("cojo cond missing snplist", {"gcta64", "cojo", "cond"},
                "cojo cond requires a SNP list file");
    expectError("cojo cond option instead of snplist",
                {"gcta64", "cojo", "cond", "--bfile", "data"},
                "cojo cond requires a SNP list file");
    expectError("cojo cond extra snplist",
                {"gcta64", "cojo", "cond", "first.txt", "second.txt"},
                "cojo cond accepts only one SNP list file");
    expectError("cojo sblup missing lambda", {"gcta64", "cojo", "sblup"},
                "cojo sblup requires a lambda");
    expectError("cojo sblup option instead of lambda",
                {"gcta64", "cojo", "sblup", "--bfile", "data"},
                "cojo sblup requires a lambda");
    expectError("cojo sblup extra lambda",
                {"gcta64", "cojo", "sblup", "1", "2"},
                "cojo sblup accepts only one lambda");

    expectError("fastbat missing subcommand", {"gcta64", "fastbat"},
                "fastbat requires a subcommand: gene, set or segment");
    expectError("fastbat subcommand is an option",
                {"gcta64", "fastbat", "--bfile", "data"},
                "fastbat requires a subcommand: gene, set or segment");
    expectError("fastbat unknown subcommand", {"gcta64", "fastbat", "explode"},
                "unknown fastbat subcommand 'explode'");
    expectError("fastbat gene missing files", {"gcta64", "fastbat", "gene"},
                "fastbat gene requires a summary file and a gene list file");
    expectError("fastbat gene missing gene list",
                {"gcta64", "fastbat", "gene", "meta"},
                "fastbat gene requires a summary file and a gene list file");
    expectError("fastbat gene option instead of gene list",
                {"gcta64", "fastbat", "gene", "meta", "--bfile", "data"},
                "fastbat gene requires a summary file and a gene list file");
    expectError("fastbat gene extra positional",
                {"gcta64", "fastbat", "gene", "meta", "genes.txt", "stray"},
                "fastbat gene requires a summary file and a gene list file");
    expectError("fastbat set missing files", {"gcta64", "fastbat", "set"},
                "fastbat set requires a summary file and a set list file");
    expectError("fastbat set missing set list",
                {"gcta64", "fastbat", "set", "meta"},
                "fastbat set requires a summary file and a set list file");
    expectError("fastbat set extra positional",
                {"gcta64", "fastbat", "set", "meta", "sets.txt", "stray"},
                "fastbat set requires a summary file and a set list file");
    expectError("fastbat segment missing summary",
                {"gcta64", "fastbat", "segment"},
                "fastbat segment requires a summary file");
    expectError("fastbat segment option instead of summary",
                {"gcta64", "fastbat", "segment", "--bfile", "data"},
                "fastbat segment requires a summary file");
    expectError("fastbat segment extra positional",
                {"gcta64", "fastbat", "segment", "meta", "10", "stray"},
                "fastbat segment accepts only one summary file and one optional size");

    {
        std::vector<std::string> tokens = {"gcta64"};
        std::vector<char*> argv = makeArgv(tokens);
        std::vector<std::string> arguments = {"stale"};
        std::string error = "stale";
        check(cli::translateSubcommand(static_cast<int>(argv.size()), argv.data(),
                                       arguments, error),
              "no command should succeed");
        check(arguments.empty(), "no command should clear arguments");
        check(error.empty(), "no command should clear the error");
    }

    if (failures != 0) {
        std::cerr << failures << " failure(s)" << std::endl;
        return 1;
    }
    std::cout << "Passed subcommand translation tests" << std::endl;
    return 0;
}
