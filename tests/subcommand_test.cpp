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
    expectSuccess("greml bivar default mapping",
                  {"gcta64", "greml", "bivar", "--grm", "g", "--pheno", "p"},
                  {"gcta64", "--reml-bivar", "--grm", "g", "--pheno", "p"});
    expectSuccess("greml bivar trait mapping",
                  {"gcta64", "greml", "bivar", "2", "1", "--grm", "g"},
                  {"gcta64", "--reml-bivar", "2", "1", "--grm", "g"});
    expectSuccess("mlma mapping",
                  {"gcta64", "mlma", "--bfile", "data", "--pheno", "p",
                   "--mlma-loco", "--out", "out"},
                  {"gcta64", "--mlma", "--bfile", "data", "--pheno", "p",
                   "--mlma-loco", "--out", "out"});
    expectSuccess("mlma loco mapping",
                  {"gcta64", "mlma", "loco", "--bfile", "data", "--pheno",
                   "p", "--out", "out"},
                  {"gcta64", "--mlma-loco", "--bfile", "data", "--pheno",
                   "p", "--out", "out"});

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

    expectSuccess("he mapping",
                  {"gcta64", "he", "--grm", "g", "--pheno", "p",
                   "--out", "out"},
                  {"gcta64", "--HEreg", "--grm", "g", "--pheno", "p",
                   "--out", "out"});
    expectSuccess("he bivar default mapping",
                  {"gcta64", "he", "bivar", "--grm", "g", "--pheno", "p"},
                  {"gcta64", "--HEreg-bivar", "--grm", "g", "--pheno", "p"});
    expectSuccess("he bivar trait mapping",
                  {"gcta64", "he", "bivar", "2", "1", "--grm", "g",
                   "--thread-num", "4"},
                  {"gcta64", "--HEreg-bivar", "2", "1", "--grm", "g",
                   "--thread-num", "4"});
    expectSuccess("pca default mapping",
                  {"gcta64", "pca", "--grm", "g", "--out", "out"},
                  {"gcta64", "--pca", "--grm", "g", "--out", "out"});
    expectSuccess("pca count mapping",
                  {"gcta64", "pca", "10", "--grm", "g"},
                  {"gcta64", "--pca", "10", "--grm", "g"});
    expectSuccess("pc-loading mapping",
                  {"gcta64", "pc-loading", "pcs", "--bfile", "data",
                   "--out", "out"},
                  {"gcta64", "--pc-loading", "pcs", "--bfile", "data",
                   "--out", "out"});
    expectSuccess("project-loading mapping",
                  {"gcta64", "project-loading", "weights", "2", "--bfile",
                   "data", "--out", "out"},
                  {"gcta64", "--project-loading", "weights", "2", "--bfile",
                   "data", "--out", "out"});
    expectSuccess("gwas-adj-pc mapping",
                  {"gcta64", "gwas-adj-pc", "pcs", "list", "--bfile", "data",
                   "--gwas-adj-pc-wind", "10000", "--out", "out"},
                  {"gcta64", "--pc-loading", "pcs", "--gwas-adj-pc", "list",
                   "--bfile", "data", "--gwas-adj-pc-wind", "10000", "--out",
                   "out"});
    expectSuccess("fst mapping",
                  {"gcta64", "fst", "--bfile", "data", "--sub-popu", "sub"},
                  {"gcta64", "--fst", "--bfile", "data", "--sub-popu", "sub"});
    expectSuccess("paa mapping",
                  {"gcta64", "paa", "ancestral.txt", "--bfile", "data"},
                  {"gcta64", "--paa", "ancestral.txt", "--bfile", "data"});
    expectSuccess("ibc mapping",
                  {"gcta64", "ibc", "--bfile", "data", "--ibc-all"},
                  {"gcta64", "--ibc", "--bfile", "data", "--ibc-all"});
    expectSuccess("blup-snp mapping",
                  {"gcta64", "blup-snp", "individual.blup", "--bfile", "data",
                   "--out", "out"},
                  {"gcta64", "--blup-snp", "individual.blup", "--bfile",
                   "data", "--out", "out"});
    expectSuccess("ld blocks mapping",
                  {"gcta64", "ld", "blocks", "target.txt", "--bfile", "data",
                   "--ld-wind", "1000"},
                  {"gcta64", "--ld", "target.txt", "--bfile", "data",
                   "--ld-wind", "1000"});
    expectSuccess("ld prune mapping",
                  {"gcta64", "ld", "prune", "0.5", "--bfile", "data",
                   "--ld-wind", "1000"},
                  {"gcta64", "--ld-pruning", "0.5", "--bfile", "data",
                   "--ld-wind", "1000"});
    expectSuccess("ld score mapping",
                  {"gcta64", "ld", "score", "--bfile", "data", "--ld-wind",
                   "1000", "--ld-score-adj"},
                  {"gcta64", "--ld-score", "--bfile", "data", "--ld-wind",
                   "1000", "--ld-score-adj"});
    expectSuccess("ld score-multi mapping",
                  {"gcta64", "ld", "score-multi", "sets.txt", "--bfile", "data",
                   "--ld-wind", "1000"},
                  {"gcta64", "--ld-score-multi", "sets.txt", "--bfile",
                   "data", "--ld-wind", "1000"});
    expectSuccess("ld score-region default mapping",
                  {"gcta64", "ld", "score-region", "--ld-file", "score.ld"},
                  {"gcta64", "--ld-score-region", "--ld-file", "score.ld"});
    expectSuccess("ld score-region size mapping",
                  {"gcta64", "ld", "score-region", "20", "--ld-file",
                   "score.ld"},
                  {"gcta64", "--ld-score-region", "20", "--ld-file",
                   "score.ld"});
    expectSuccess("ld max-rsq mapping",
                  {"gcta64", "ld", "max-rsq", "--bfile", "data",
                   "--ld-wind", "1000"},
                  {"gcta64", "--ld-max-rsq", "--bfile", "data",
                   "--ld-wind", "1000"});
    expectSuccess("gsmr mapping",
                  {"gcta64", "gsmr", "exposures.txt", "outcomes.txt",
                   "--bfile", "data", "--gsmr-direction", "2"},
                  {"gcta64", "--gsmr-file", "exposures.txt", "outcomes.txt",
                   "--bfile", "data", "--gsmr-direction", "2"});
    expectSuccess("mtcojo mapping",
                  {"gcta64", "mtcojo", "traits.txt", "--bfile", "data",
                   "--ref-ld-chr", "ref"},
                  {"gcta64", "--mtcojo-file", "traits.txt", "--bfile", "data",
                   "--ref-ld-chr", "ref"});
    expectSuccess("ecojo select mapping",
                  {"gcta64", "ecojo", "select", "summary.ma", "--efile",
                   "expression.txt", "--ecojo-p", "0.01"},
                  {"gcta64", "--ecojo-slct", "--ecojo", "summary.ma",
                   "--efile", "expression.txt", "--ecojo-p", "0.01"});
    expectSuccess("ecojo blup mapping",
                  {"gcta64", "ecojo", "blup", "summary.ma", "0.5", "--efile",
                   "expression.txt"},
                  {"gcta64", "--ecojo-blup", "0.5", "--ecojo", "summary.ma",
                   "--efile", "expression.txt"});
    expectSuccess("erm mapping",
                  {"gcta64", "erm", "expression.txt", "--out", "out"},
                  {"gcta64", "--make-erm", "--efile", "expression.txt",
                   "--out", "out"});
    expectSuccess("erm gz mapping",
                  {"gcta64", "erm", "gz", "expression.txt", "--out", "out"},
                  {"gcta64", "--make-erm-gz", "--efile", "expression.txt",
                   "--out", "out"});
    expectSuccess("erm alg mapping",
                  {"gcta64", "erm", "alg", "2", "expression.txt", "--out",
                   "out"},
                  {"gcta64", "--make-erm-alg", "2", "--efile",
                   "expression.txt", "--out", "out"});
    expectSuccess("simu qt mapping",
                  {"gcta64", "simu", "qt", "--bfile", "data", "--simu-rep",
                   "2"},
                  {"gcta64", "--simu-qt", "--bfile", "data", "--simu-rep",
                   "2"});
    expectSuccess("simu cc mapping",
                  {"gcta64", "simu", "cc", "20", "30", "--bfile", "data",
                   "--simu-k", "0.5"},
                  {"gcta64", "--simu-cc", "20", "30", "--bfile", "data",
                   "--simu-k", "0.5"});

    expectError("make-grm positional", {"gcta64", "make-grm", "stray"},
                "make-grm does not take positional arguments");
    expectError("make-grm trailing positional",
                {"gcta64", "make-grm", "--bfile", "data", "stray"},
                "make-grm does not take positional arguments");
    expectError("greml positional", {"gcta64", "greml", "stray"},
                "greml does not take positional arguments");
    expectError("greml bivar missing second trait",
                {"gcta64", "greml", "bivar", "1"},
                "greml bivar requires two traits");
    expectError("greml bivar option instead of second trait",
                {"gcta64", "greml", "bivar", "1", "--grm", "g"},
                "greml bivar requires two traits");
    expectError("greml bivar extra trait",
                {"gcta64", "greml", "bivar", "1", "2", "3"},
                "greml bivar accepts only two traits");
    expectError("mlma positional", {"gcta64", "mlma", "stray"},
                "mlma does not take positional arguments");
    expectError("mlma loco positional",
                {"gcta64", "mlma", "loco", "stray"},
                "mlma loco does not take positional arguments");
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

    expectError("he unknown subcommand", {"gcta64", "he", "explode"},
                "unknown he subcommand 'explode'");
    expectError("he bivar missing second trait",
                {"gcta64", "he", "bivar", "1"},
                "he bivar requires two traits");
    expectError("he bivar option instead of second trait",
                {"gcta64", "he", "bivar", "1", "--grm", "g"},
                "he bivar requires two traits");
    expectError("he bivar extra trait",
                {"gcta64", "he", "bivar", "1", "2", "3"},
                "he bivar accepts only two traits");
    expectError("pca extra positional", {"gcta64", "pca", "10", "20"},
                "pca accepts only one number of principal components");
    expectError("pc-loading missing file", {"gcta64", "pc-loading"},
                "pc-loading requires a PC file");
    expectError("pc-loading option instead of file",
                {"gcta64", "pc-loading", "--bfile", "data"},
                "pc-loading requires a PC file");
    expectError("pc-loading extra positional",
                {"gcta64", "pc-loading", "first", "second"},
                "pc-loading accepts only one PC file");
    expectError("project-loading missing count",
                {"gcta64", "project-loading", "weights"},
                "project-loading requires a PC file and a PC count");
    expectError("project-loading option instead of count",
                {"gcta64", "project-loading", "weights", "--bfile", "data"},
                "project-loading requires a PC file and a PC count");
    expectError("project-loading extra positional",
                {"gcta64", "project-loading", "weights", "2", "stray"},
                "project-loading accepts only one PC file and one PC count");
    expectError("gwas-adj-pc missing list",
                {"gcta64", "gwas-adj-pc", "pcs"},
                "gwas-adj-pc requires a PC file and a summary list file");
    expectError("gwas-adj-pc option instead of list",
                {"gcta64", "gwas-adj-pc", "pcs", "--bfile", "data"},
                "gwas-adj-pc requires a PC file and a summary list file");
    expectError("gwas-adj-pc extra positional",
                {"gcta64", "gwas-adj-pc", "pcs", "list", "stray"},
                "gwas-adj-pc accepts only one PC file and one summary list file");
    expectError("fst positional", {"gcta64", "fst", "stray"},
                "fst does not take positional arguments");
    expectError("paa missing file", {"gcta64", "paa"},
                "paa requires an ancestral allele file");
    expectError("paa option instead of file",
                {"gcta64", "paa", "--bfile", "data"},
                "paa requires an ancestral allele file");
    expectError("paa extra positional", {"gcta64", "paa", "first", "second"},
                "paa accepts only one ancestral allele file");
    expectError("ibc positional", {"gcta64", "ibc", "stray"},
                "ibc does not take positional arguments");
    expectError("blup-snp missing file", {"gcta64", "blup-snp"},
                "blup-snp requires an individual BLUP file");
    expectError("blup-snp option instead of file",
                {"gcta64", "blup-snp", "--bfile", "data"},
                "blup-snp requires an individual BLUP file");
    expectError("blup-snp extra positional",
                {"gcta64", "blup-snp", "first", "second"},
                "blup-snp accepts only one individual BLUP file");
    expectError("ld missing subcommand", {"gcta64", "ld"},
                "ld requires a subcommand: blocks <snplist>, prune <rsq>, score, score-multi <set-list>, score-region [size] or max-rsq");
    expectError("ld subcommand is an option",
                {"gcta64", "ld", "--bfile", "data"},
                "ld requires a subcommand: blocks <snplist>, prune <rsq>, score, score-multi <set-list>, score-region [size] or max-rsq");
    expectError("ld unknown subcommand", {"gcta64", "ld", "explode"},
                "unknown ld subcommand 'explode'");
    expectError("ld blocks missing snplist", {"gcta64", "ld", "blocks"},
                "ld blocks requires a SNP list file");
    expectError("ld blocks option instead of snplist",
                {"gcta64", "ld", "blocks", "--bfile", "data"},
                "ld blocks requires a SNP list file");
    expectError("ld blocks extra snplist",
                {"gcta64", "ld", "blocks", "first", "second"},
                "ld blocks accepts only one SNP list file");
    expectError("ld prune missing threshold", {"gcta64", "ld", "prune"},
                "ld prune requires a pruning r2 threshold");
    expectError("ld prune option instead of threshold",
                {"gcta64", "ld", "prune", "--bfile", "data"},
                "ld prune requires a pruning r2 threshold");
    expectError("ld prune extra threshold",
                {"gcta64", "ld", "prune", "0.5", "0.6"},
                "ld prune accepts only one pruning r2 threshold");
    expectError("ld score positional", {"gcta64", "ld", "score", "stray"},
                "ld score does not take positional arguments");
    expectError("ld score-multi missing set list",
                {"gcta64", "ld", "score-multi"},
                "ld score-multi requires a set list file");
    expectError("ld score-multi option instead of set list",
                {"gcta64", "ld", "score-multi", "--bfile", "data"},
                "ld score-multi requires a set list file");
    expectError("ld score-multi extra set list",
                {"gcta64", "ld", "score-multi", "first", "second"},
                "ld score-multi accepts only one set list file");
    expectError("ld score-region extra size",
                {"gcta64", "ld", "score-region", "10", "20"},
                "ld score-region accepts only one region size");
    expectError("ld max-rsq positional",
                {"gcta64", "ld", "max-rsq", "stray"},
                "ld max-rsq does not take positional arguments");
    expectError("gsmr missing lists", {"gcta64", "gsmr"},
                "gsmr requires an exposure list and an outcome list");
    expectError("gsmr missing outcome list",
                {"gcta64", "gsmr", "exposures.txt"},
                "gsmr requires an exposure list and an outcome list");
    expectError("gsmr option instead of outcome list",
                {"gcta64", "gsmr", "exposures.txt", "--bfile", "data"},
                "gsmr requires an exposure list and an outcome list");
    expectError("gsmr extra positional",
                {"gcta64", "gsmr", "exposures.txt", "outcomes.txt", "stray"},
                "gsmr accepts only one exposure list and one outcome list");
    expectError("mtcojo missing list", {"gcta64", "mtcojo"},
                "mtcojo requires a trait list file");
    expectError("mtcojo option instead of list",
                {"gcta64", "mtcojo", "--bfile", "data"},
                "mtcojo requires a trait list file");
    expectError("mtcojo extra positional",
                {"gcta64", "mtcojo", "first", "second"},
                "mtcojo accepts only one trait list file");
    expectError("ecojo missing subcommand", {"gcta64", "ecojo"},
                "ecojo requires a subcommand: select <ma> or blup <ma> <lambda>");
    expectError("ecojo subcommand is an option",
                {"gcta64", "ecojo", "--efile", "expression.txt"},
                "ecojo requires a subcommand: select <ma> or blup <ma> <lambda>");
    expectError("ecojo unknown subcommand", {"gcta64", "ecojo", "explode"},
                "unknown ecojo subcommand 'explode'");
    expectError("ecojo select missing summary",
                {"gcta64", "ecojo", "select"},
                "ecojo select requires a summary file");
    expectError("ecojo select option instead of summary",
                {"gcta64", "ecojo", "select", "--efile", "expression.txt"},
                "ecojo select requires a summary file");
    expectError("ecojo select extra summary",
                {"gcta64", "ecojo", "select", "first.ma", "second.ma"},
                "ecojo select accepts only one summary file");
    expectError("ecojo blup missing lambda",
                {"gcta64", "ecojo", "blup", "summary.ma"},
                "ecojo blup requires a summary file and a lambda");
    expectError("ecojo blup option instead of lambda",
                {"gcta64", "ecojo", "blup", "summary.ma", "--efile",
                 "expression.txt"},
                "ecojo blup requires a summary file and a lambda");
    expectError("ecojo blup extra positional",
                {"gcta64", "ecojo", "blup", "summary.ma", "0.5", "stray"},
                "ecojo blup accepts only one summary file and one lambda");
    expectError("erm missing expression", {"gcta64", "erm"},
                "erm requires an expression file");
    expectError("erm option instead of expression",
                {"gcta64", "erm", "--make-erm"},
                "erm requires an expression file");
    expectError("erm extra positional",
                {"gcta64", "erm", "first", "second"},
                "erm accepts only one expression file");
    expectError("erm gz missing expression", {"gcta64", "erm", "gz"},
                "erm gz requires an expression file");
    expectError("erm gz option instead of expression",
                {"gcta64", "erm", "gz", "--make-erm"},
                "erm gz requires an expression file");
    expectError("erm gz extra positional",
                {"gcta64", "erm", "gz", "first", "second"},
                "erm gz accepts only one expression file");
    expectError("erm alg missing expression",
                {"gcta64", "erm", "alg", "2"},
                "erm alg requires an algorithm and an expression file");
    expectError("erm alg option instead of expression",
                {"gcta64", "erm", "alg", "2", "--make-erm"},
                "erm alg requires an algorithm and an expression file");
    expectError("erm alg extra positional",
                {"gcta64", "erm", "alg", "2", "first", "second"},
                "erm alg accepts only one algorithm and one expression file");
    expectError("simu missing subcommand", {"gcta64", "simu"},
                "simu requires a subcommand: qt or cc <cases> <controls>");
    expectError("simu subcommand is an option",
                {"gcta64", "simu", "--bfile", "data"},
                "simu requires a subcommand: qt or cc <cases> <controls>");
    expectError("simu unknown subcommand", {"gcta64", "simu", "explode"},
                "unknown simu subcommand 'explode'");
    expectError("simu qt positional", {"gcta64", "simu", "qt", "stray"},
                "simu qt does not take positional arguments");
    expectError("simu cc missing counts", {"gcta64", "simu", "cc"},
                "simu cc requires the number of cases and controls");
    expectError("simu cc missing controls",
                {"gcta64", "simu", "cc", "20"},
                "simu cc requires the number of cases and controls");
    expectError("simu cc option instead of controls",
                {"gcta64", "simu", "cc", "20", "--bfile", "data"},
                "simu cc requires the number of cases and controls");
    expectError("simu cc extra positional",
                {"gcta64", "simu", "cc", "20", "20", "stray"},
                "simu cc accepts only the number of cases and controls");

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
