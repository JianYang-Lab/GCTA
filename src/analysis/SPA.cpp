#include "analysis/SPA.h"

#include "analysis/StatLib.h"

#include "infra/Matrix.hpp"

#include <cmath>
#include <limits>

using Eigen::ArrayXd;



    double SPA::K1adj(double t1, double q){
        //ArrayXd temp1 = mu1 * (-geno * t1).exp() + mu;
        //ArrayXd temp2 = mu * geno;
        if(bFast){
            double temp2dtemp1 = ((muNZ * gNZ)/((1.0 - muNZ) * (-gNZ * t1).exp() + muNZ)).sum();
            return temp2dtemp1 + NAmu + NAsigma * t1 - q;
        }else{
            return ((mu * geno)/((1.0 - mu) * (-geno * t1).exp() + mu)).sum() - q;
        }
    }

    double SPA::K2(double t1){
        if(bFast){
            static thread_local ArrayXd genot1exp, div21;
            genot1exp.resize(gNZ.size());
            div21.resize(gNZ.size());
            genot1exp = (-gNZ * t1).exp();
            div21 = (mu1muNZG * genot1exp) / ((1.0 - muNZ) * genot1exp + muNZ).square();
            return ((!div21.isNaN()).select(div21, 0)).sum() + NAsigma;
        }else{
            static thread_local ArrayXd genot1exp, div21;
            genot1exp.resize(geno.size());
            div21.resize(geno.size());
            genot1exp = (-geno * t1).exp();
            div21 = (mu1muG * genot1exp) / ((1.0 - mu) * genot1exp + mu).square();
            return ((!div21.isNaN()).select(div21, 0)).sum();
        }
    }

    double SPA::Korg(double t1){
        return (1.0 - mu + mu * (geno * t1).exp()).log().sum();
    }

    struct KS{ double k1; double k2;};

    inline void SPA::KorgK2(double t1, KS *ks){
        if(bFast){
            static thread_local ArrayXd genot1exp, div21;
            genot1exp.resize(gNZ.size());
            div21.resize(gNZ.size());
            genot1exp = (-gNZ * t1).exp();
            div21 = (mu1muNZG * genot1exp) / ((1.0 - muNZ) * genot1exp + muNZ).square();
            ks->k2 = ((!div21.isNaN()).select(div21, 0)).sum() + NAsigma;
            ks->k1 = (1.0 - muNZ + muNZ / genot1exp).log().sum() + NAmu * t1 + 0.5 * NAsigma * t1 * t1;
        }else{
            static thread_local ArrayXd genot1exp, div21;
            genot1exp.resize(geno.size());
            div21.resize(geno.size());
            genot1exp = (-geno * t1).exp();
            div21 = (mu1muG * genot1exp) / ((1.0 - mu) * genot1exp + mu).square();
            ks->k2 = ((!div21.isNaN()).select(div21, 0)).sum();
            ks->k1 = (1.0 - mu + mu / genot1exp).log().sum();
        }
    }

    double SPA::getSaddleProb(double zeta, double q){
        KS ks;
        KorgK2(zeta, &ks);
        //double k1 = Korg(zeta);
        //double k2 = K2(zeta);
        double k1 = ks.k1;
        double k2 = ks.k2;
        double pval = 0;
        if(std::isfinite(k1) && std::isfinite(k2)){
            double temp1 = zeta * q - k1;
            double w = sgn(zeta) * std::sqrt(2.0) * std::sqrt(temp1);
            double wi = 1.0 / w;
            double v = zeta * std::sqrt(k2);
            double z_test = w + wi * std::log(v * wi);
            if(z_test > 0){
                pval = StatLib::pnorm(z_test, false);
            }else{
                pval = StatLib::pnorm(z_test, true);
            }
        }
        return(pval);
    }

    SPA::K1Res SPA::getRootK1(double init, double q, double thresh, int maxIter){
        K1Res res;
        if(q >= gPos || q <= gNeg){
            res.root = std::numeric_limits<double>::infinity();
            res.nIter = 0;
            res.bConverge = true;
            return(res);
        }else{
            double t1 = init;
            double K1eval = K1adj(t1, q);
            double prevJump = std::numeric_limits<double>::infinity();
            int nIter = 1;
            while(true){
                double K2eval = K2(t1);
                double tnew = t1 - K1eval / K2eval;
                if(!std::isfinite(tnew)){
                    res.bConverge = false;
                    break;
                }
                if(std::abs(tnew - t1) <= thresh){
                    res.bConverge = true;
                    break;
                }
                if(nIter == maxIter){
                    res.bConverge = false;
                    break;
                }
                double newK1 = K1adj(tnew, q);
                if(sgn(K1eval) != sgn(newK1)){
                    double absTnewT1 = std::abs(tnew - t1);
                    if(absTnewT1 > prevJump - thresh){
                        tnew = t1 + sgn(newK1 - K1eval) * prevJump * 0.5;
                        newK1 = K1adj(tnew, q);
                        prevJump = prevJump * 0.5;
                    }else{
                        prevJump = absTnewT1;
                    }
                }
                nIter++;
                t1 = tnew;
                K1eval = newK1;
            }
            res.root = t1;
            res.nIter = nIter;
            /*
               if(!res.bConverge){
               printVector(K1evals, "K1eval");
               printVector(prevJumps, "prevJump");
               printVector(K2evals, "K2eval");
               printVector(newK1s, "newK1");
               printVector(tnews, "tnew");
            //output the tempory
            }
            */
            return(res);
        }
    }

SPA::SPA(const Eigen::VectorXd &mu, double q, double qinv, const Eigen::Ref<const Eigen::VectorXd> &rgen, const std::vector<uint32_t> &index){
        this->mu = mu.array();
        nSample = mu.size();
        this->q = q;
        this->qinv = qinv;
        //new (&geno) Map<VectorXd>(xp, nSample);
        this->geno = rgen.array();
        //LOGGER << "geno address: " << static_cast<void *>(geno.data()) << std::endl;
        //LOGGER << "orig address: " << static_cast<void *>(rgen.data()) << std::endl;
        //LOGGER.e(0, "debug");
        //double gPos = (geno.array()>0).select(geno, 0).sum();
        //double gNeg = (geno.array()<0).select(geno, 0).sum();
        gPos = 0;
        gNeg = 0;
        for(int i = 0; i < nSample; i++){
            double tgeno = geno[i];
            if(tgeno > 0){
                gPos+=tgeno;
            }else{
                gNeg+=tgeno;
            }
        }

        mu1muG = this->mu * (1.0 - this->mu) * geno.square();

        int nNZ = index.size();
        bFast = false;
        if((double)nNZ / nSample < 0.5){
            bFast = true;
            muNZ.resize(nNZ);
            mu1muNZG.resize(nNZ);
            gNZ.resize(nNZ);
            int curIndex = 0;
            for(int i=0; i < nNZ; i++){
                int tempIndex = index[i];
                muNZ[curIndex] = this->mu[tempIndex];
                mu1muNZG[curIndex] = mu1muG[tempIndex];
                gNZ[curIndex] = geno[tempIndex];
                curIndex++;
            }

            NAmu = (qinv + q) * 0.5 - (gNZ * muNZ).sum();
            NAsigma = mu1muG.sum() - mu1muNZG.sum();

        }
    }

    void SPA::saddleProb(SPARes *res){
        K1Res k1Res = getRootK1(0, q);
        K1Res k2Res = getRootK1(0, qinv);
        if(k1Res.bConverge && k2Res.bConverge){
            double p1 = getSaddleProb(k1Res.root, q);
            double p2 = getSaddleProb(k2Res.root, qinv);
            res->p_adj = std::abs(p1) + std::abs(p2);
            res->bConverge = true;
        }else{
            res->p_adj = std::numeric_limits<double>::quiet_NaN();
            res->bConverge = false;
        }

        if(res->p_adj != 0 && res->p / res->p_adj > 1000){
            res->p_adj = res->p;
            res->bConverge = false;
        }
    }
