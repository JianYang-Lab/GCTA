#ifndef PLINK_WRITER_H
#define PLINK_WRITER_H

#include <string>
#include <vector>

namespace PlinkWriter {
    struct Sample {
        std::string familyId;
        std::string individualId;
        std::string fatherId;
        std::string motherId;
        int sex;
        double phenotype;
    };

    struct Marker {
        int chromosome;
        std::string name;
        double geneticDistance;
        int position;
        std::string allele1;
        std::string allele2;
    };

    struct Input {
        const std::vector<Sample> &samples;
        const std::vector<Marker> &markers;
        const std::vector<std::vector<bool>> &snp1;
        const std::vector<std::vector<bool>> &snp2;
        const std::vector<int> &include;
        const std::vector<int> &keep;
    };

    void write(const Input &input, const std::string &outputPrefix);
}

#endif
