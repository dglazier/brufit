#pragma once

#include "BruMcmc.h" // Ensures BruMcmcCovariance is available
#include <TString.h>
#include <TMatrixDSym.h>
#include <TList.h>
#include <RooArgSet.h>
#include <RooArgList.h>
#include <vector>
#include <string>
#include <map>

namespace HS {
namespace FIT {

    class Binner;

// ========================================================================
    // Helper Class: Validates, aligns, and loads external Covariance Matrices
    // ========================================================================
    class BruCovarianceReader {
    public:
      
        BruCovarianceReader() = default;
        ~BruCovarianceReader() = default;

        // Loads the matrix and its associated parameter names from the file.
        // Supports:
        //  - TMatrixDSym (with TList of names, or fallback to finalParameters / MinuitResult / ResultTree)
        //  - RooFitResult (extracts covarianceMatrix and floatParsFinal automatically)
        //  - TDirectory subfolder matching binName
        //  - Matrix names with binName suffix (e.g. PosteriorCovariance_Eg3.12_)
        Bool_t Load(const TString& filePath, const TString& matrixName, const TString& listName = "", const TString& binName = "");

        // Validates dimensions and physically reorders the matrix to match the target RooFit order.
        // If the loaded matrix has a superset of parameters, it extracts the matching submatrix.
        Bool_t AlignAndValidate(const RooArgSet& currentPars);

        // Returns a const reference to the fully aligned matrix object
        const TMatrixDSym& GetMatrix() const { return fMatrix; }

        // Parameter names loaded from the file
        const std::vector<std::string>& GetSavedNames() const { return fSavedNames; }

        void Clear() {
            fMatrix.Clear();
            fMatrix.ResizeTo(0, 0);
            fSavedNames.clear();
        }

        // Generic, non-RooFit dependent method to save a matrix and its parameters
        static Bool_t SaveThis(const TString& filePath, const TString& matrixName, 
                               const TMatrixDSym& mat, const std::vector<std::string>& params);

    private:
        TMatrixDSym fMatrix; //!
        std::vector<std::string> fSavedNames; //!
    };  
    // ========================================================================
    // MCMC Class: Phase 1 (Seq Burn-in) -> Phase 3 (Fixed Covariance)
    // Supports Single-Bin and Multiple-Bin Fits
    // ========================================================================
    class BruMcmcFixedCovariance : public BruMcmcCovariance {
    public:
        // Constructor 1: Direct file path, format pattern (%s, %.3f), or directory
        BruMcmcFixedCovariance(const TString& covFilePath, const TString& matrixName = "PosteriorCovariance", 
			       std::vector<Int_t> Niters = {1000, 10000}, Int_t Nburn = 10, Float_t norm = 0.01, 
			       float target = 0.234, float accmin = 0.15, float accmax = 0.35);

        BruMcmcFixedCovariance(const TString& covFilePath, const TString& matrixName, 
			       std::vector<Double_t> Nuser, Int_t Nburn = 10, Float_t norm = 0.01, 
			       float target = 0.234, float accmin = 0.15, float accmax = 0.35);

        // Constructor 2: With initial values file and scale
        BruMcmcFixedCovariance(const TString& covFilePath, const TString& matrixName,
                               const TString& initValuesFile, Double_t initScale = 1.0,
			       std::vector<Int_t> Niters = {1000, 10000}, Int_t Nburn = 10, Float_t norm = 0.01, 
			       float target = 0.234, float accmin = 0.15, float accmax = 0.35);

        BruMcmcFixedCovariance(const TString& covFilePath, const TString& matrixName,
                               const TString& initValuesFile, Double_t initScale,
			       std::vector<Double_t> Nuser, Int_t Nburn = 10, Float_t norm = 0.01, 
			       float target = 0.234, float accmin = 0.15, float accmax = 0.35);

        // Constructor 3: Directory + minimizer name (e.g., "outBins/", "HSMinuit2")
        BruMcmcFixedCovariance(const TString& resultDir, const TString& resultMinimiser, const TString& matrixName,
			       std::vector<Int_t> Niters = {1000, 10000}, Int_t Nburn = 10, Float_t norm = 0.01, 
			       float target = 0.234, float accmin = 0.15, float accmax = 0.35);

        BruMcmcFixedCovariance(const TString& resultDir, const TString& resultMinimiser, const TString& matrixName,
			       std::vector<Double_t> Nuser, Int_t Nburn = 10, Float_t norm = 0.01, 
			       float target = 0.234, float accmin = 0.15, float accmax = 0.35);

        BruMcmcFixedCovariance() : BruMcmcCovariance() {
            SetNameTitle("BruMcmcFixedCovariance", "BruMcmcFixedCovariance minimiser");
        }

        // Copy constructor & Clone for multi-processing (Multi::Go) and FitManager
        BruMcmcFixedCovariance(const BruMcmcFixedCovariance& other);
        TObject* Clone(const char* newname = "") const override;
      
        ~BruMcmcFixedCovariance() override = default;

        void Run(Setup& setup, RooAbsData& fitdata) override;
        
        void SetCovarianceList(const TString& listName) { fListName = listName; }
        void SetShrinkage(Double_t shrinkage) { _shrinkage = shrinkage; }

        // Multiple Binning: Explicit Mapping APIs
        void SetBinFile(const TString& binName, const TString& path) { fBinFilesMap[binName] = path; }
        void SetBinFile(Int_t binIdx, const TString& path) { fBinIdxFilesMap[binIdx] = path; }
        
        void SetBinFiles(const std::map<TString, TString>& binMap) { fBinFilesMap = binMap; }
        void SetBinFiles(const std::map<Int_t, TString>& binMap) { fBinIdxFilesMap = binMap; }
        void SetBinFiles(const std::vector<TString>& binVec) { fBinFilesVec = binVec; }
        void SetBinFiles(std::initializer_list<TString> binList) { fBinFilesVec = binList; }

        // Binner class integration: automatically maps bin files to Binner bin names
        void SetBinFiles(Binner& binner, const std::vector<TString>& fileList);
        void SetBinFiles(Binner& binner, const TString& filePattern);

        void SetBinMatrix(const TString& binName, const TString& matrixName) { fBinMatricesMap[binName] = matrixName; }
        void SetBinMatrix(Int_t binIdx, const TString& matrixName) { fBinIdxMatricesMap[binIdx] = matrixName; }
        void SetBinMatrices(const std::map<TString, TString>& matMap) { fBinMatricesMap = matMap; }
        void SetBinMatrices(const std::map<Int_t, TString>& matMap) { fBinIdxMatricesMap = matMap; }

        void SetBinCovariance(const TString& binName, const TString& filePath, const TString& matrixName = "PosteriorCovariance") {
            SetBinFile(binName, filePath);
            SetBinMatrix(binName, matrixName);
        }
        void SetBinCovariance(Int_t binIdx, const TString& filePath, const TString& matrixName = "PosteriorCovariance") {
            SetBinFile(binIdx, filePath);
            SetBinMatrix(binIdx, matrixName);
        }

        // Load explicit mapping from text file: lines of "<binName_or_idx> <filePath> [matrixName]"
        Bool_t LoadBinMapFile(const TString& mapFile);

        void SetCurrentBinIndex(Int_t idx) { fCurrentBinIndex = idx; }
        Int_t GetCurrentBinIndex() const { return fCurrentBinIndex; }
        void ResetBinIndex() { fCurrentBinIndex = 0; }

        void SetCurrentBinCenter(Double_t center) { fCurrentBinCenter = center; }
        Double_t GetCurrentBinCenter() const { return fCurrentBinCenter; }

        // Per-bin initial values support directly in MCMC
        void SetInitValues(const TString& filePath, Double_t scale = 1.0, const TString& histPrefix = "h1_norm_");
        void SetInitValueScale(Double_t scale) { fInitValueScale = scale; }
        void SetInitHistPrefix(const TString& prefix) { fInitHistPrefix = prefix; }

        void SetBinInitVal(Int_t binIdx, const TString& parName, Double_t val) { fBinIdxInitVals[binIdx][parName] = val; }
        void SetBinInitVal(const TString& binName, const TString& parName, Double_t val) { fBinNameInitVals[binName][parName] = val; }
        void SetBinInitVals(Int_t binIdx, const std::map<TString, Double_t>& vals) { fBinIdxInitVals[binIdx] = vals; }
        void SetBinInitVals(const TString& binName, const std::map<TString, Double_t>& vals) { fBinNameInitVals[binName] = vals; }
        void SetBinInitFile(Int_t binIdx, const TString& filePath) { fBinIdxInitFiles[binIdx] = filePath; }
        void SetBinInitFile(const TString& binName, const TString& filePath) { fBinNameInitFiles[binName] = filePath; }

        void ApplyInitValues(Setup& setup);
        TString ResolveInitFilePath(const TString& binName) const;

        // Bailout parameters
        void SetBailoutParameters(Int_t threshold, Double_t minAcc = 0.0) {
            fBailoutThreshold = threshold;
            fBailoutAcceptance = minAcc;
            BruMcmc::SetBailoutParameters(threshold, minAcc);
        }
        Int_t GetBailoutThreshold() const { return fBailoutThreshold; }
        Double_t GetBailoutAcceptance() const { return fBailoutAcceptance; }

        // Directory & Pattern APIs
        void SetCovarianceDir(const TString& resultDir, const TString& resultMinimiser = "HSMinuit2") {
            fCovDir = resultDir;
            fMinimiserName = resultMinimiser;
        }
        void SetCovariancePath(const TString& path) { fCovFilePath = path; }
        void SetMatrixName(const TString& name) { fMatrixName = name; }

        // Resolution helpers
        TString ResolveFilePath(const TString& binName);
        TString ResolveMatrixName(const TString& binName) const;
        Double_t ExtractBinCenter(const TString& binName) const;

    private:
        BruCovarianceReader _covReader; //!

        TString fCovFilePath;
        TString fMatrixName = "PosteriorCovariance";
        TString fListName;       

        Double_t _shrinkage = 0.15; 

        // Multi-binning members
        TString fCovDir; //!
        TString fMinimiserName; //!
        std::map<TString, TString> fBinFilesMap; //!
        std::map<Int_t, TString>   fBinIdxFilesMap; //!
        std::vector<TString>       fBinFilesVec; //!
        std::map<TString, TString> fBinMatricesMap; //!
        std::map<Int_t, TString>   fBinIdxMatricesMap; //!
        Int_t fCurrentBinIndex = 0; //!
        Double_t fCurrentBinCenter = 0.0; //!
        
        // Initial values members
        Bool_t fUseInitValues = kFALSE; //!
        TString fInitValueFile; //!
        Double_t fInitValueScale = 1.0; //!
        TString fInitHistPrefix = "h1_norm_"; //!
        std::map<Int_t, std::map<TString, Double_t>> fBinIdxInitVals; //!
        std::map<TString, std::map<TString, Double_t>> fBinNameInitVals; //!
        std::map<Int_t, TString> fBinIdxInitFiles; //!
        std::map<TString, TString> fBinNameInitFiles; //!
        
        // Bailout members
        Int_t fBailoutThreshold = 3000; //!
        Double_t fBailoutAcceptance = 0.0; //!
        
        ClassDefOverride(HS::FIT::BruMcmcFixedCovariance, 2);
    };

} // namespace FIT
} // namespace HS
