#ifndef LD_WORKFLOW_H
#define LD_WORKFLOW_H

#include "data/GenotypeData.h"

#include <Eigen/Dense>

#include <string>
#include <vector>

// Terminal driver for the LD structure analyses: block estimation, single and
// multi-component LD scores, regional LD scores, maximum pairwise LD and
// legacy LD pruning. It takes over the genotype data base slice so the
// genotype readers operate on the same legacy marker and sample state.
class LDWorkflow : public GenotypeData {
  public:
    enum class Operation {
        Blocks,
        MeanRsq,
        MultiSet,
        Region,
        MaxRsq,
        Prune,
    };

    struct Options {
        Operation operation = Operation::Blocks;
        int step = 10;
        double windowSize = 0.0;
        double alpha = 0.05;
        bool includeQ = false;
        bool saveRam = false;
        double rsqCutoff = 0.0;
        bool dominance = false;
        std::string multiSetFile;
        std::string regionFile;
        int segmentSize = 100000;
        double pruningCutoff = -1.0;
        bool adjustLdScore = false;
    };

    LDWorkflow(GenotypeData&& data, Options options);

    void run();

  private:
    void runBlocks();
    void runMeanRsq();
    void runMultiSet();
    void runRegion();
    void runMaxRsq();
    void runPrune();

    MatrixXf readGenotypeMatrix(std::vector<int>& indices, bool dominance);
    void getLdBlockPoints(std::vector<int>& primary, std::vector<int>& secondary,
                          std::vector<int>& limits, int windowBp, int windowSnp = 0);
    void accumulateLdBlocks(const std::vector<int>& points, const std::vector<int>& limits,
                            eigenVector& meanRsq, eigenVector& snpNum, eigenVector& maxRsq,
                            bool second, double rsqCutoff, bool dominance);

    Options _options;
};

#endif
