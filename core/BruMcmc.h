////////////////////////////////////////////////////////////////
///
///Class:               BruMcmc
///Description:
///           

#pragma once

#include "Minimiser.h"
#include "BruSequentialProposal.h"
#include "BruCovarianceProposal.h"
#include "BruMappedRhat.h"
#include <RooAbsData.h>
#include <TTree.h>
#include <RooStats/MarkovChain.h>
#include <RooStats/ProposalFunction.h>
#include <RooFitResult.h>
#include <RooProduct.h>
#include <RooAddition.h>
#include <TMatrixDSym.h>
#include <memory> 
#include <vector>

namespace HS{
  namespace FIT{
    // Define an enum to switch between tuning modes globally
    enum class McmcTuneMode {
        kAcceptance,
        kMappedRhat
    };
    
    struct NLLCache {
      std::unique_ptr<RooAbsReal> baseNll;
      std::unique_ptr<RooRealVar> alphaVar;
      std::unique_ptr<RooProduct> correctedNll;  
      std::unique_ptr<RooAbsReal> constraintNll; 
      std::unique_ptr<RooAddition> totalNll;     
      RooAbsReal* finalNll = nullptr;            
    };
    
    class BruMcmc  : public Minimiser {
      
    public:

      BruMcmc(Int_t Niter=100,Int_t Nburn=10, Float_t norm=0.1): fNumIters(Niter),fNumBurnInSteps(Nburn),fNorm(norm){
        SetNameTitle("HSBruMcmc","BruMcmc minimiser");
      }
      ~BruMcmc() override = default;

      void Run(Setup &setup,RooAbsData &fitdata) override;

      void FitTo();
      
      file_uptr SaveInfo() override;
      void AddFormulaToMCMCTree();
      
      Bool_t MakeChain();
      TMatrixDSym MakeMinuitCovarianceMatrix();
      TMatrixDSym MakeMcmcCovarianceMatrix(TTree* tree, size_t burnin, Bool_t decoupleYields = kTRUE, Double_t shrinkageAlpha = -1.0, Double_t minRelCov = 1e-4);
      TTree* GetTree(){return fTreeMCMC;}
      Double_t SumWeights();
      Double_t SumWeights2();
      
      void NoWeightCorrection(){fCorrectForWeights=kFALSE;}
      
      void Result();
      Double_t NLL(){ return (fMeanNLL < 1e11) ? fMeanNLL : (fChain ? fChain->NLL() : 0.0); }

      // Post-burn-in Chain NLL & Convergence Diagnostic Getters
      Double_t GetMeanNLL() const { return fMeanNLL; }
      Double_t GetSigmaNLL() const { return fSigmaNLL; }
      Double_t GetMinNLL() const { return fMinNLL; }
      Double_t GetMaxRhat() const { return fMaxRhat; }
      Double_t GetMinESS() const { return fMinESS; }
      Double_t GetMeanESS() const { return fMeanESS; }
      Bool_t   WasRescued() const { return fWasRescued; }

      //MCMCCalculator
      void InitModel(); 
      
      void SetData(RooAbsData& data) { fData = &data; }
      void SetPdf(RooAbsPdf& pdf) { fPdf = &pdf; }
      void SetPriorPdf(RooAbsPdf& pdf) { fPriorPdf = &pdf; }
      void SetParameters(const RooArgSet& set) { fPOI.removeAll(); fPOI.add(set); }
      void SetChainParameters(const RooArgSet & set) { fChainParams.removeAll(); fChainParams.add(set); }
      void SetNuisanceParameters(const RooArgSet& set) {fNuisParams.removeAll(); fNuisParams.add(set);}
      void SetConditionalObservables(const RooArgSet& set) {fConditionalObs.removeAll(); fConditionalObs.add(set);}
      void SetGlobalObservables(const RooArgSet& set) {fGlobalObs.removeAll(); fGlobalObs.add(set);}
      void SetProposalFunction(RooStats::ProposalFunction& proposalFunction) { fPropFunc = &proposalFunction; }
      void SetNumIters(Int_t numIters) { fNumIters = numIters; }
      void SetNumBurnInSteps(Int_t numBurnInSteps) { fNumBurnInSteps = numBurnInSteps; }

      void SetupBasicUsage();
      void SetKeepStart(Bool_t keep=kTRUE){fKeepStart=keep;}
      virtual void SetTuneCovariance(Bool_t keep=kTRUE){fTuneCovStep=keep;}

      virtual Int_t GetNumBurnInSteps()const {return fNumBurnInSteps;}

      void SetAbsoluteMinAcceptance(Double_t acc) { fAbsoluteMinAcc = acc; }

      void SetDesiredAcceptance(Double_t min,Double_t max,Double_t target=0){
        fMinAcc = (min < fAbsoluteMinAcc) ? fAbsoluteMinAcc : min;
        fMaxAcc = max;
        
        if(target)
          fTargetAcc=target;
        else
          fTargetAcc = (fMaxAcc-fMinAcc)/2;
      }
      
      void SetUncorrelateYields(Int_t un){fUncorrelateYields=un;}
      void SetParVals(RooArgSet* toThesePars);
 
      void SetTag(const TString& tag){fFileTag=tag;}
      const TString& GetTag()const {return fFileTag;}
      void SaveStepInfo();

      void SetCyclicParameters(const RooArgList& cyclics) { fCyclicPars.removeAll(); fCyclicPars.add(cyclics); }

      void SetBailoutParameters(Int_t threshold, Double_t minAcc = 0.0) {
          fBailoutThreshold = threshold;
          fBailoutAcceptance = minAcc;
      }
      Int_t GetBailoutThreshold() const { return fBailoutThreshold; }
      Double_t GetBailoutAcceptance() const { return fBailoutAcceptance; }

   protected :
      bool RunHastings(RooAbsReal* nll);
      void SaveChainToTree();
      void CalculateChainNLLStats();
      size_t FindStationaryBurnIn(TTree* tree, Int_t nPars) const;

      void AddEntryBranch();
      void CleanMakeChain(){};

      // Modular Covariance Matrix Helpers
      std::vector<double> ExtractChainMeans(TTree* tree, size_t burnin, Int_t Nentries, Int_t Npars, 
                                            std::vector<Double_t>& params, const std::vector<bool>& isCyclic, 
                                            const std::vector<double>& minVal, const std::vector<double>& maxVal);
                                            
      TMatrixDSym CalculateEmpiricalCovariance(TTree* tree, size_t burnin, Int_t Nentries, Int_t Npars, 
                                               std::vector<Double_t>& params, const std::vector<double>& means, 
                                               const std::vector<bool>& isCyclic, const std::vector<double>& minVal, 
                                               const std::vector<double>& maxVal);
                                               
      void ApplyLinearShrinkage(TMatrixDSym& covMat, const std::vector<bool>& isYield, Double_t alpha, Double_t minRelCov);
      void DecoupleYields(TMatrixDSym& covMat, const std::vector<bool>& isYield);
      
      std::unique_ptr<RooStats::MarkovChain> fChain; //!
      std::unique_ptr<RooDataSet> fChainData;        //!
      std::unique_ptr<RooArgSet> fParams;            //!
  
      void BuildBatchedNLLs(int numBatches);
      void ClearBatches();
      void SetStochasticSwapping(int freq) { fBatchSwapFreq = freq; }

      std::vector<std::unique_ptr<RooAbsData>> fBatchedData;   //!
      std::vector<std::unique_ptr<NLLCache>> fBatchedNLLCache; //!
      std::vector<RooAbsReal*> fBatchedNLLPointers;            //!
      int fBatchSwapFreq = 0;

      RooAbsReal* BuildNLL(RooAbsData* data,
               std::unique_ptr<RooAbsReal>& baseNll,
               std::unique_ptr<RooRealVar>& alphaVar,
               std::unique_ptr<RooProduct>& correctedNll,
               std::unique_ptr<RooAbsReal>& constraintNll,
               std::unique_ptr<RooAddition>& totalNll);
     
      TTree* fTreeMCMC=nullptr; //!
      Bool_t fCorrectForWeights=kTRUE;
      
      std::shared_ptr<TFile> fTempFile; //!
      file_uptr fOutFile;               //!
      TString fFileTag;
      
      Bool_t fKeepStart=kFALSE; 
      Bool_t fMCMCHelp=kFALSE;
      Bool_t fTuneCovStep=kTRUE;
      
      RooArgSet   fPOI;        
      RooArgSet   fNuisParams; 
      RooArgSet   fChainParams; 
      RooArgSet   fConditionalObs; 
      RooArgSet   fGlobalObs;     
      RooStats::ProposalFunction* fPropFunc{}; //!
      RooAbsPdf * fPdf=nullptr;                //!
      RooAbsPdf * fPriorPdf=nullptr;           //!
      Int_t fNumIters; 
      Int_t fNumBurnInSteps; 

      Int_t fNumBins{}; 
      Int_t fWarmup{}; 
      Float_t fNorm=1;
      Int_t fNumBurnInStepsCov; 

      std::vector<Double_t> _formVals;      //!
      std::vector<TBranch*> _formBranches;  //!

      Double_t fChainAcceptance=0; //!
      Int_t fLastEvalErrorCount=0;//!
      Double_t fMinAcc=0.15;
      Double_t fMaxAcc=0.3;
      Double_t fTargetAcc=0.234;
      
      Double_t fAbsoluteMinAcc=0.001; 
      
      Int_t  fUncorrelateYields=0;
      Int_t  fBailoutThreshold = 3000;
      Double_t fBailoutAcceptance = 0.0;

      RooArgList fCyclicPars;

      Bool_t _isBatchMode=kFALSE;
      Bool_t _isCovarianceMode=kFALSE;
      Bool_t _isTuningMode=kFALSE;
      Bool_t _isResultMode=kFALSE;

      // Locked Beta Factor & Chain Summary Metrics
      Double_t fCachedBetaVal = -1.0; //!
      Double_t fLastBetaFactor = 1.0; //!
      Double_t fMeanNLL = 1e12;       //!
      Double_t fSigmaNLL = 0.0;       //!
      Double_t fMinNLL = 1e12;        //!
      Double_t fMaxRhat = BruMappedRhat::kConvergenceFailure; //!
      Double_t fMinESS = 0.0;         //!
      Double_t fMeanESS = 0.0;        //!
      Bool_t   fWasRescued = kFALSE;  //!

      // Tuning State Variables
      McmcTuneMode _tuneMode = McmcTuneMode::kAcceptance; 
      Int_t _rhatWindowSize = 5000;
      Double_t _rhatTarget = 1.1;
      Int_t _rhatMaxRetries = 6;
      
      ClassDefOverride(HS::FIT::BruMcmc,1);
      
     };

    class BruMcmcSeq  : public BruMcmc {
      
    public:

      BruMcmcSeq(Int_t Niter=100,Int_t Nburn=10, Float_t norm=0.1):
        BruMcmc(Niter,Nburn,norm){
        SetNameTitle("BruMcmcSeq","BruMcmcSeq minimiser");
      }

      void Run(Setup &setup,RooAbsData &fitdata) override;

      ClassDefOverride(HS::FIT::BruMcmcSeq,1);
   };

    class BruMcmcSeqHelper  : public BruMcmc {
      
    public:
      
      BruMcmcSeqHelper(Int_t Niter=100,Int_t Nburn=10, Float_t norm=0.1,float target=0.234,float accmin=0.15,float accmax=0.35):BruMcmc(Niter,Nburn,norm),
        _proposal{norm,target,accmin,accmax}{
        SetNameTitle("HSBruMcmcSeqHelper","BruMcmcSeqHelper minimiser");
      }
  
      void Run(Setup &setup,RooAbsData &fitdata) override;

    private:
      BruSequentialProposal _proposal;
      
      ClassDefOverride(HS::FIT::BruMcmcSeqHelper,1);
   };

   class BruMcmcCovariance  : public BruMcmc {
      
    public:
      
      BruMcmcCovariance(Int_t Niter=100,Int_t Nburn=10, Float_t norm=0.01,float target=0.234,float accmin=0.15,float accmax=0.35):
        BruMcmc(Niter,Nburn,norm),
        _propSeq{norm,target,accmin,accmax},
        _propCov{norm,target,accmin,accmax}
     {
       SetNameTitle("BruMcmcCovariance","BruMcmcCovariance minimiser");
       SetDesiredAcceptance(accmin,accmax,target);
     }

     // Accepts {Nuser1, Nuser2, Nuser3} multipliers (or legacy sample counts)
     BruMcmcCovariance(std::vector<Double_t> Nuser,Int_t Nburn=10, Float_t norm=0.01,float target=0.234,float accmin=0.16,float accmax=0.3):
        BruMcmc(100,Nburn,norm),
        _propSeq{norm,target,accmin,accmax},
        _propCov{norm,target,accmin,accmax},
        _fUserScaleVec{Nuser}
    {
       SetNameTitle("BruMcmcCovariance","BruMcmcCovariance minimiser");
       SetDesiredAcceptance(accmin,accmax,target);
    }

     BruMcmcCovariance(std::vector<Int_t> Niters,Int_t Nburn=10, Float_t norm=0.01,float target=0.234,float accmin=0.16,float accmax=0.3):
        BruMcmc(Niters.empty() ? 100 : Niters[0],Nburn,norm),
        _propSeq{norm,target,accmin,accmax},
        _propCov{norm,target,accmin,accmax},
        _fNumItersVec{Niters}
    {
       SetNameTitle("BruMcmcCovariance","BruMcmcCovariance minimiser");
       SetDesiredAcceptance(accmin,accmax,target);
       _fUserScaleVec.assign(Niters.begin(), Niters.end());
    }
  
     void Run(Setup &setup,RooAbsData &fitdata) override;

     void TurnOffSequential(){_doSeq=kFALSE;}
     void TurnOffNDStep(){_doND=kFALSE;}
     void TurnOffCovariance(){_doCov=kFALSE;}
     void TuneCovarianceStep(Bool_t tune=kTRUE){ _tuneCovStep=tune; fTuneCovStep=tune; }
     void SetTuneCovariance(Bool_t keep=kTRUE) override { _tuneCovStep=keep; fTuneCovStep=keep; }
     
     // --------------------------------------------------------
     // Per-Parameter Sample Scaling Configuration
     // Formula: N_phase_i = Nuser_i * N_base_i * N_parameters
     // Default base values: N1 = 500 (1D), N2 = 5000 (ND), N3 = 250 (Cov)
     // (For N_pars = 40 at Lmax=4, {1, 1, 1} -> {20000, 200000, 10000})
     // --------------------------------------------------------
     void SetBaseSamplesPerParameter(Int_t n1 = 500, Int_t n2 = 5000, Int_t n3 = 250) {
       _baseSamplesPerPar = {n1, n2, n3};
     }
     void SetScaleSamplesByParams(Bool_t scale = kTRUE) { _scaleSamplesByPars = scale; }

     // --------------------------------------------------------
     // Robust Configuration Setters
     // --------------------------------------------------------
     void SetTuningMode(McmcTuneMode mode) { _tuneMode = mode; }
     void SetGibbsBlockSize(Int_t size) { _NGibbs = size; }
     void SetColdWarmUpAcceptance(Double_t acc) { _coldTargetAcc = acc; }
    
     void SetDiagnosticTuningParameters(Int_t initialWindow = 1000, Double_t targetRhat = 1.05, Double_t essFraction = 0.08, Int_t maxRetries = 6) {
            _rhatWindowSize = initialWindow;
            _rhatTarget = targetRhat;
            _essFraction = essFraction; 
            _rhatMaxRetries = maxRetries;
        }

     void SetRhatTuningParameters(Int_t initialWindow = 1000, Double_t targetRhat = 1.05, Int_t maxRetries = 6) {
         SetDiagnosticTuningParameters(initialWindow, targetRhat, _essFraction, maxRetries);
     }
     void SetRhatTuningParameters(Int_t initialWindow, Double_t targetRhat, Double_t essFraction, Int_t maxRetries = 6) {
         SetDiagnosticTuningParameters(initialWindow, targetRhat, essFraction, maxRetries);
     }
        
     void ChangeNIter(){
       if(_iNIter==_fNumItersVec.size()) return;
        SetNumIters(_fNumItersVec[_iNIter]);
       std::cout<<" change nuiters "<<_fNumItersVec[_iNIter]<<" "<<_iNIter<<" "<<_fNumItersVec.size()<<std::endl;
       _iNIter++;
     }
     void ResetNIter() { _iNIter = 0; }

     const TMatrixDSym& GetLastPosteriorCov() const { return fLastPosteriorCov; }
     const std::vector<Double_t>& GetLastRhatVals() const { return fLastRhatVals; }
     const std::vector<Double_t>& GetLastEssVals() const { return fLastEssVals; }

   protected:
        void ConfigureSampleCounts(Int_t nActivePars);
        virtual Bool_t ExecutePhase1_BurnIn(Int_t maxRetries, Int_t numBatches);
        virtual Bool_t ExecutePhase2_Mapping(Int_t maxRetries);
        Bool_t ExecutePhase3_Tuning(const RooArgSet& activePars, Int_t maxRetries = 10);
        Bool_t ExecuteTuning_Acceptance(const RooArgSet& activePars, Int_t maxRetries = 8);
        Bool_t ExecuteTuning_MappedRhat(const RooArgSet& activePars, Int_t maxRetries = 6);
        virtual Bool_t ExecutePhase4_Official();
        std::vector<RooArgList> BuildDiagnosticGroups(const RooArgSet& activePars);
        void RestorePhase2Params();
        void WriteDiagnosticsAndCovariance(const TMatrixDSym& finalCovMat,
                                           const std::vector<Double_t>& rhatVals,
                                           const std::vector<Double_t>& essVals);

        BruSequentialProposal _propSeq;
        BruCovarianceProposal _propCov;

        std::vector<Int_t> _fNumItersVec;
        std::vector<Double_t> _fUserScaleVec;
        std::vector<Int_t> _baseSamplesPerPar = {50, 500, 100};
        Bool_t _scaleSamplesByPars = kTRUE;
        UInt_t _iNIter = 0;
        
        Bool_t _doSeq = kTRUE;
        Bool_t _doND = kTRUE;
        Bool_t _doCov = kTRUE;
        Bool_t _tuneCovStep = kFALSE;
        Double_t _essFraction = 0.08; 
        
        Int_t _NGibbs = 0;               
        Double_t _coldTargetAcc = 0.15;  

        std::unique_ptr<RooArgSet> fPhase2EndParams; //!
        TMatrixDSym fLastPosteriorCov;               //!
        std::vector<Double_t> fLastRhatVals;         //!
        std::vector<Double_t> fLastEssVals;          //!

      ClassDefOverride(HS::FIT::BruMcmcCovariance,1);
   };

  }//namespace FIT
}//namespace HS
