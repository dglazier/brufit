#include "BruFixedCovariance.h"
#include "Binner.h"
#include <TFile.h>
#include <TH1.h>
#include <TObjString.h>
#include <TObjArray.h>
#include <TSystem.h>
#include <TDirectory.h>
#include <TTree.h>
#include <RooRealVar.h>
#include <RooFitResult.h>
#include <RooDataSet.h>
#include <iostream>
#include <fstream>
#include <memory>
#include <algorithm>
#include <cmath>

namespace HS {
namespace FIT {

    // ========================================================================
    // BruCovarianceReader Implementation
    // ========================================================================
    Bool_t BruCovarianceReader::SaveThis(const TString& filePath, const TString& matrixName, 
                                         const TMatrixDSym& mat, const std::vector<std::string>& params) {
        std::unique_ptr<TFile> file(TFile::Open(filePath, "RECREATE"));
        if (!file || file->IsZombie()) {
            std::cerr << "BruCovarianceReader::SaveThis - ERROR: Cannot create file " << filePath << std::endl;
            return kFALSE;
        }

        // 1. Write the Matrix
        mat.Write(matrixName);

        // 2. Build and write the Parameter Name List
        TList nameList;
        nameList.SetName(matrixName + "_Names");
        for (const auto& name : params) {
            nameList.Add(new TObjString(name.c_str()));
        }
        
        nameList.Write(nameList.GetName(), TObject::kSingleKey);
        
        file->Close();
        std::cout << "BruCovarianceReader::SaveThis - SUCCESS: Matrix and parameter list saved to " << filePath << std::endl;
        return kTRUE;
    }

    Bool_t BruCovarianceReader::Load(const TString& filePath, const TString& matrixName, const TString& listName, const TString& binName) {
        Clear();
        
        std::unique_ptr<TFile> file(TFile::Open(filePath, "READ"));
        if (!file || file->IsZombie()) {
            std::cerr << "BruCovarianceReader::Load - ERROR: Cannot open file " << filePath << std::endl;
            return kFALSE;
        }

        // Determine target directory (root file level or bin sub-directory if present)
        TDirectory* targetDir = file.get();
        if (!binName.IsNull()) {
            TDirectory* subDir = nullptr;
            file->GetObject(binName, subDir);
            if (subDir) {
                targetDir = subDir;
                std::cout << "BruCovarianceReader::Load - Located bin directory '" << binName << "' inside file." << std::endl;
            }
        }

        TString effListName = listName;
        if (effListName.IsNull()) effListName = matrixName + "_Names";

        // 1. Try finding a TMatrixDSym
        TMatrixDSym* rawMatrix = dynamic_cast<TMatrixDSym*>(targetDir->Get(matrixName));
        if (!rawMatrix && !binName.IsNull()) {
            rawMatrix = dynamic_cast<TMatrixDSym*>(targetDir->Get(matrixName + "_" + binName));
        }
        if (!rawMatrix && targetDir != file.get()) {
            rawMatrix = dynamic_cast<TMatrixDSym*>(file->Get(matrixName));
            if (!rawMatrix && !binName.IsNull()) {
                rawMatrix = dynamic_cast<TMatrixDSym*>(file->Get(matrixName + "_" + binName));
            }
        }

        // Automatic fallback across common matrix object names
        if (!rawMatrix) {
            std::vector<TString> commonNames = {"MyCovMatrix", "PosteriorCovariance", "BruCovMatrix", "covMatrix", "CovarianceMatrix"};
            for (const auto& cname : commonNames) {
                rawMatrix = dynamic_cast<TMatrixDSym*>(targetDir->Get(cname));
                if (!rawMatrix && targetDir != file.get()) rawMatrix = dynamic_cast<TMatrixDSym*>(file->Get(cname));
                if (rawMatrix) break;
            }
        }

        if (rawMatrix) {
            fMatrix.ResizeTo(*rawMatrix);
            fMatrix = *rawMatrix; 

            // Search for parameter names list
            TList* rawList = dynamic_cast<TList*>(targetDir->Get(effListName));
            if (!rawList && !binName.IsNull()) {
                rawList = dynamic_cast<TList*>(targetDir->Get(effListName + "_" + binName));
            }
            if (!rawList && targetDir != file.get()) {
                rawList = dynamic_cast<TList*>(file->Get(effListName));
                if (!rawList && !binName.IsNull()) {
                    rawList = dynamic_cast<TList*>(file->Get(effListName + "_" + binName));
                }
            }

            if (rawList) {
                for (int i = 0; i < rawList->GetSize(); ++i) {
                    auto* objStr = dynamic_cast<TObjString*>(rawList->At(i));
                    if (objStr) {
                        fSavedNames.push_back(objStr->GetString().Data());
                    }
                }
            } else {
                // Check if parameter names are stored in a comma-separated TObjString (e.g. linear algebra ROOT files)
                TObjString* paramNamesObj = dynamic_cast<TObjString*>(targetDir->Get("paramNames"));
                if (!paramNamesObj && targetDir != file.get()) {
                    paramNamesObj = dynamic_cast<TObjString*>(file->Get("paramNames"));
                }
                if (paramNamesObj) {
                    std::stringstream ss(paramNamesObj->GetString().Data());
                    std::string pName;
                    while (std::getline(ss, pName, ',')) {
                        size_t first = pName.find_first_not_of(" \t\r\n");
                        size_t last = pName.find_last_not_of(" \t\r\n");
                        if (first != std::string::npos && last != std::string::npos) {
                            fSavedNames.push_back(pName.substr(first, (last - first + 1)));
                        }
                    }
                } else {
                    // Fallback 1: Extract from RooDataSet "finalParameters"
                    auto* finalDS = dynamic_cast<RooDataSet*>(targetDir->Get("finalParameters"));
                    if (!finalDS && targetDir != file.get()) {
                        finalDS = dynamic_cast<RooDataSet*>(file->Get("finalParameters"));
                    }
                    if (finalDS) {
                        const auto* argSet = finalDS->get();
                        for (auto* arg : *argSet) {
                            TString aname = arg->GetName();
                            if (aname != "NLL" && aname != "status" && aname != "fgID") {
                                fSavedNames.push_back(aname.Data());
                            }
                        }
                    } else {
                        // Fallback 2: Extract from RooFitResult "MinuitResult"
                        auto* fitRes = dynamic_cast<RooFitResult*>(targetDir->Get("MinuitResult"));
                        if (!fitRes && targetDir != file.get()) {
                            fitRes = dynamic_cast<RooFitResult*>(file->Get("MinuitResult"));
                        }
                        if (fitRes) {
                            const auto& pars = fitRes->floatParsFinal();
                            for (int i = 0; i < pars.getSize(); ++i) {
                                fSavedNames.push_back(pars[i].GetName());
                            }
                        } else {
                            // Fallback 3: Extract from ResultTree / MCMCTree branches
                            auto* tree = dynamic_cast<TTree*>(targetDir->Get("ResultTree"));
                            if (!tree) tree = dynamic_cast<TTree*>(targetDir->Get("MCMCTree"));
                            if (!tree && targetDir != file.get()) {
                                tree = dynamic_cast<TTree*>(file->Get("ResultTree"));
                                if (!tree) tree = dynamic_cast<TTree*>(file->Get("MCMCTree"));
                            }
                            if (tree) {
                                auto* branches = tree->GetListOfBranches();
                                for (int i = 0; i < branches->GetSize(); ++i) {
                                    TString bname = branches->At(i)->GetName();
                                    if (bname != "NLL" && bname != "status" && bname != "fgID" && bname != "Entry") {
                                        fSavedNames.push_back(bname.Data());
                                    }
                                }
                            }
                        }
                    }
                }
            }

            if (fSavedNames.empty()) {
                std::cerr << "BruCovarianceReader::Load - WARNING: Loaded TMatrixDSym '" << matrixName 
                          << "' but could not find associated parameter names in " << filePath << std::endl;
                return kFALSE;
            }

            std::cout << "BruCovarianceReader::Load - SUCCESS: Loaded TMatrixDSym '" << matrixName 
                      << "' (" << fMatrix.GetNrows() << "x" << fMatrix.GetNcols() << ") with " 
                      << fSavedNames.size() << " parameters from " << filePath << std::endl;
            return kTRUE;
        }

        // 2. Try finding a RooFitResult (from Minuit2/AmpMinuit2)
        RooFitResult* fitRes = dynamic_cast<RooFitResult*>(targetDir->Get(matrixName));
        if (!fitRes && (matrixName == "MinuitResult" || matrixName == "HSMinuit2" || matrixName == "Minuit2" || matrixName == "AmpMinuit2" || matrixName == "PosteriorCovariance")) {
            fitRes = dynamic_cast<RooFitResult*>(targetDir->Get("MinuitResult"));
        }
        if (!fitRes && targetDir != file.get()) {
            fitRes = dynamic_cast<RooFitResult*>(file->Get(matrixName));
            if (!fitRes) fitRes = dynamic_cast<RooFitResult*>(file->Get("MinuitResult"));
        }

        if (fitRes) {
            fMatrix.ResizeTo(fitRes->covarianceMatrix());
            fMatrix = fitRes->covarianceMatrix();
            const auto& floatPars = fitRes->floatParsFinal();
            for (int i = 0; i < floatPars.getSize(); ++i) {
                fSavedNames.push_back(floatPars[i].GetName());
            }
            std::cout << "BruCovarianceReader::Load - SUCCESS: Extracted covariance matrix from RooFitResult '" 
                      << fitRes->GetName() << "' (" << fMatrix.GetNrows() << "x" << fMatrix.GetNcols() << ") from " 
                      << filePath << std::endl;
            return kTRUE;
        }

        std::cerr << "BruCovarianceReader::Load - ERROR: Cannot find TMatrixDSym or RooFitResult named '" 
                  << matrixName << "' in " << filePath << std::endl;
        return kFALSE;
    }

    Bool_t BruCovarianceReader::AlignAndValidate(const RooArgSet& currentPars) {
        Int_t nPars = currentPars.getSize();
        
        // Extract Target Names
        std::vector<std::string> targetNames;
        for (auto* arg : currentPars) {
            targetNames.push_back(arg->GetName());
        }

        // Build Index Map [Target Index -> Source Matrix Index]
        std::vector<int> indexMap(nPars, -1);
        Bool_t mappingSuccessful = kTRUE;

        for (size_t t = 0; t < targetNames.size(); ++t) {
            auto it = std::find(fSavedNames.begin(), fSavedNames.end(), targetNames[t]);
            if (it != fSavedNames.end()) {
                indexMap[t] = std::distance(fSavedNames.begin(), it);
            } else {
                std::cerr << "BruCovarianceReader::AlignAndValidate - FATAL: Required model parameter '" 
                          << targetNames[t] << "' is MISSING from the loaded matrix." << std::endl;
                mappingSuccessful = kFALSE;
            }
        }

        if (!mappingSuccessful) {
            std::cerr << "\n--- PARAMETERS AVAILABLE IN LOADED MATRIX (" << fSavedNames.size() << ") ---" << std::endl;
            for (const auto& name : fSavedNames) std::cerr << "  " << name << std::endl;
            std::cerr << "--- PARAMETERS REQUIRED BY CURRENT FIT (" << targetNames.size() << ") ---" << std::endl;
            for (const auto& name : targetNames) std::cerr << "  " << name << std::endl;
            std::cerr << "---------------------------------------------\n" << std::endl;
            return kFALSE;
        }

        // Check if reordering / subsetting is necessary
        bool needsReorder = (fMatrix.GetNrows() != nPars);
        if (!needsReorder) {
            for (size_t i = 0; i < indexMap.size(); ++i) {
                if (indexMap[i] != static_cast<int>(i)) { 
                    needsReorder = true; 
                    break; 
                }
            }
        }

        // Permute / slice the Matrix Physically
        if (needsReorder) {
            std::cout << "BruCovarianceReader::AlignAndValidate - Aligning and mapping matrix rows/cols to current parameters (" 
                      << nPars << "x" << nPars << ")..." << std::endl;
            TMatrixDSym alignedMat(nPars);
            
            for (int i = 0; i < nPars; ++i) {
                for (int j = 0; j < nPars; ++j) {
                    alignedMat(i, j) = fMatrix(indexMap[i], indexMap[j]);
                }
            }
            
            fMatrix.ResizeTo(alignedMat);
            fMatrix = alignedMat;          // Replace with properly ordered matrix
            fSavedNames = targetNames;     // Sync internal name list
        }

        std::cout << "BruCovarianceReader::AlignAndValidate - SUCCESS: Matrix dimensions (" 
                  << fMatrix.GetNrows() << "x" << fMatrix.GetNcols() 
                  << ") and parameter alignment complete." << std::endl;
        return kTRUE;
    }

    // ========================================================================
    // BruMcmcFixedCovariance Implementation
    // ========================================================================
    BruMcmcFixedCovariance::BruMcmcFixedCovariance(const TString& covFilePath, const TString& matrixName, 
                                                   std::vector<Int_t> Niters, Int_t Nburn, Float_t norm, 
                                                   float target, float accmin, float accmax)
        : BruMcmcCovariance(Niters, Nburn, norm, target, accmin, accmax),
          fCovFilePath(covFilePath),
          fMatrixName(matrixName),
          fListName(matrixName + "_Names") 
    {
        SetNameTitle("BruMcmcFixedCovariance", "BruMcmcFixedCovariance minimiser");
    }

    BruMcmcFixedCovariance::BruMcmcFixedCovariance(const TString& covFilePath, const TString& matrixName, 
                                                   std::vector<Double_t> Nuser, Int_t Nburn, Float_t norm, 
                                                   float target, float accmin, float accmax)
        : BruMcmcCovariance(Nuser, Nburn, norm, target, accmin, accmax),
          fCovFilePath(covFilePath),
          fMatrixName(matrixName),
          fListName(matrixName + "_Names") 
    {
        SetNameTitle("BruMcmcFixedCovariance", "BruMcmcFixedCovariance minimiser");
    }

    BruMcmcFixedCovariance::BruMcmcFixedCovariance(const TString& covFilePath, const TString& matrixName,
                                                   const TString& initValuesFile, Double_t initScale,
                                                   std::vector<Int_t> Niters, Int_t Nburn, Float_t norm, 
                                                   float target, float accmin, float accmax)
        : BruMcmcCovariance(Niters, Nburn, norm, target, accmin, accmax),
          fCovFilePath(covFilePath),
          fMatrixName(matrixName),
          fListName(matrixName + "_Names"),
          fUseInitValues(kTRUE),
          fInitValueFile(initValuesFile),
          fInitValueScale(initScale)
    {
        SetNameTitle("BruMcmcFixedCovariance", "BruMcmcFixedCovariance minimiser");
    }

    BruMcmcFixedCovariance::BruMcmcFixedCovariance(const TString& covFilePath, const TString& matrixName,
                                                   const TString& initValuesFile, Double_t initScale,
                                                   std::vector<Double_t> Nuser, Int_t Nburn, Float_t norm, 
                                                   float target, float accmin, float accmax)
        : BruMcmcCovariance(Nuser, Nburn, norm, target, accmin, accmax),
          fCovFilePath(covFilePath),
          fMatrixName(matrixName),
          fListName(matrixName + "_Names"),
          fUseInitValues(kTRUE),
          fInitValueFile(initValuesFile),
          fInitValueScale(initScale)
    {
        SetNameTitle("BruMcmcFixedCovariance", "BruMcmcFixedCovariance minimiser");
    }

    BruMcmcFixedCovariance::BruMcmcFixedCovariance(const TString& resultDir, const TString& resultMinimiser, 
                                                   const TString& matrixName,
                                                   std::vector<Int_t> Niters, Int_t Nburn, Float_t norm, 
                                                   float target, float accmin, float accmax)
        : BruMcmcCovariance(Niters, Nburn, norm, target, accmin, accmax),
          fMatrixName(matrixName),
          fListName(matrixName + "_Names"),
          fCovDir(resultDir),
          fMinimiserName(resultMinimiser)
    {
        SetNameTitle("BruMcmcFixedCovariance", "BruMcmcFixedCovariance minimiser");
    }

    BruMcmcFixedCovariance::BruMcmcFixedCovariance(const TString& resultDir, const TString& resultMinimiser, 
                                                   const TString& matrixName,
                                                   std::vector<Double_t> Nuser, Int_t Nburn, Float_t norm, 
                                                   float target, float accmin, float accmax)
        : BruMcmcCovariance(Nuser, Nburn, norm, target, accmin, accmax),
          fMatrixName(matrixName),
          fListName(matrixName + "_Names"),
          fCovDir(resultDir),
          fMinimiserName(resultMinimiser)
    {
        SetNameTitle("BruMcmcFixedCovariance", "BruMcmcFixedCovariance minimiser");
    }

    BruMcmcFixedCovariance::BruMcmcFixedCovariance(const BruMcmcFixedCovariance& other)
        : BruMcmcCovariance(other),
          fCovFilePath(other.fCovFilePath),
          fMatrixName(other.fMatrixName),
          fListName(other.fListName),
          _shrinkage(other._shrinkage),
          fCovDir(other.fCovDir),
          fMinimiserName(other.fMinimiserName),
          fBinFilesMap(other.fBinFilesMap),
          fBinIdxFilesMap(other.fBinIdxFilesMap),
          fBinFilesVec(other.fBinFilesVec),
          fBinMatricesMap(other.fBinMatricesMap),
          fBinIdxMatricesMap(other.fBinIdxMatricesMap),
          fCurrentBinIndex(other.fCurrentBinIndex),
          fCurrentBinCenter(other.fCurrentBinCenter),
          fUseInitValues(other.fUseInitValues),
          fInitValueFile(other.fInitValueFile),
          fInitValueScale(other.fInitValueScale),
          fInitHistPrefix(other.fInitHistPrefix),
          fBinIdxInitVals(other.fBinIdxInitVals),
          fBinNameInitVals(other.fBinNameInitVals),
          fBinIdxInitFiles(other.fBinIdxInitFiles),
          fBinNameInitFiles(other.fBinNameInitFiles),
          fBailoutThreshold(other.fBailoutThreshold),
          fBailoutAcceptance(other.fBailoutAcceptance)
    {
        SetNameTitle(other.GetName(), other.GetTitle());
        // Copy base BruMcmc configurations
        fNumIters = other.fNumIters;
        fNumBurnInSteps = other.fNumBurnInSteps;
        fNorm = other.fNorm;
        fTargetAcc = other.fTargetAcc;
        fMinAcc = other.fMinAcc;
        fMaxAcc = other.fMaxAcc;
        fKeepStart = other.fKeepStart;
        fUncorrelateYields = other.fUncorrelateYields;
        fFileTag = other.fFileTag;
        fCyclicPars = other.fCyclicPars;
        fBailoutThreshold = other.fBailoutThreshold;
        fBailoutAcceptance = other.fBailoutAcceptance;

        // Copy BruMcmcCovariance configurations
        _fNumItersVec = other._fNumItersVec;
        _fUserScaleVec = other._fUserScaleVec;
        _baseSamplesPerPar = other._baseSamplesPerPar;
        _scaleSamplesByPars = other._scaleSamplesByPars;
        _iNIter = other._iNIter;
        _doSeq = other._doSeq;
        _doND = other._doND;
        _doCov = other._doCov;
        _tuneCovStep = other._tuneCovStep;
        fTuneCovStep = other.fTuneCovStep;
        _tuneMode = other._tuneMode;
        _rhatWindowSize = other._rhatWindowSize;
        _rhatTarget = other._rhatTarget;
        _essFraction = other._essFraction;
        _rhatMaxRetries = other._rhatMaxRetries;
        _NGibbs = other._NGibbs;
        _coldTargetAcc = other._coldTargetAcc;

        // Synchronize proposal acceptance limits
        _propSeq.SetAcceptanceRange(fMinAcc, fMaxAcc);
        _propSeq.SetTargetAccept(fTargetAcc);
        _propCov.SetAcceptanceRange(fMinAcc, fMaxAcc);
        _propCov.SetTargetAccept(fTargetAcc);
        _propSeq.SetGibbsBlockSize(_NGibbs);
        _propCov.SetGibbsBlockSize(_NGibbs);
    }

    TObject* BruMcmcFixedCovariance::Clone(const char* /*newname*/) const {
        return new BruMcmcFixedCovariance(*this);
    }

    void BruMcmcFixedCovariance::SetBinFiles(Binner& binner, const std::vector<TString>& fileList) {
        binner.InitBins();
        UInt_t nBins = binner.GetSize();
        for (UInt_t i = 0; i < fileList.size() && i < nBins; ++i) {
            TString bName = binner.BinName(i);
            SetBinFile(bName, fileList[i]);
            SetBinFile(static_cast<Int_t>(i), fileList[i]);
        }
    }

    void BruMcmcFixedCovariance::SetBinFiles(Binner& binner, const TString& filePattern) {
        binner.InitBins();
        UInt_t nBins = binner.GetSize();
        for (UInt_t i = 0; i < nBins; ++i) {
            TString bName = binner.BinName(i);
            TString path;
            if (filePattern.Contains("%s")) path = Form(filePattern.Data(), bName.Data());
            else if (filePattern.Contains("%d")) path = Form(filePattern.Data(), i);
            else path = filePattern;
            SetBinFile(bName, path);
            SetBinFile(static_cast<Int_t>(i), path);
        }
    }

    Bool_t BruMcmcFixedCovariance::LoadBinMapFile(const TString& mapFile) {
        std::ifstream infile(mapFile.Data());
        if (!infile.is_open()) {
            std::cerr << "BruMcmcFixedCovariance::LoadBinMapFile - ERROR: Cannot open mapping file " << mapFile << std::endl;
            return kFALSE;
        }

        std::string rawline;
        int count = 0;
        while (std::getline(infile, rawline)) {
            TString line(rawline.c_str());
            line = line.Strip(TString::kBoth);
            if (line.IsNull() || line.BeginsWith("#") || line.BeginsWith("//")) continue;

            TObjArray* tokens = line.Tokenize(" \t,;");
            if (tokens && tokens->GetEntries() >= 2) {
                TString key = ((TObjString*)tokens->At(0))->GetString().Strip(TString::kBoth);
                TString file = ((TObjString*)tokens->At(1))->GetString().Strip(TString::kBoth);
                TString mat = "";
                if (tokens->GetEntries() >= 3) {
                    mat = ((TObjString*)tokens->At(2))->GetString().Strip(TString::kBoth);
                }

                if (key.IsDigit()) {
                    Int_t idx = key.Atoi();
                    SetBinFile(idx, file);
                    if (!mat.IsNull()) SetBinMatrix(idx, mat);
                } else {
                    SetBinFile(key, file);
                    if (!mat.IsNull()) SetBinMatrix(key, mat);
                }
                count++;
            }
            if (tokens) delete tokens;
        }

        std::cout << "BruMcmcFixedCovariance::LoadBinMapFile - SUCCESS: Loaded " 
                  << count << " explicit bin mappings from " << mapFile << std::endl;
        return (count > 0);
    }

    TString BruMcmcFixedCovariance::ResolveFilePath(const TString& binName) {
        // 1. Explicit mapping by bin name
        if (!binName.IsNull() && fBinFilesMap.count(binName)) {
            return fBinFilesMap[binName];
        }

        // 2. Explicit mapping by integer bin index (map)
        if (fBinIdxFilesMap.count(fCurrentBinIndex)) {
            return fBinIdxFilesMap[fCurrentBinIndex];
        }

        // 3. Explicit mapping by sequential bin index (vector)
        if (fCurrentBinIndex >= 0 && fCurrentBinIndex < static_cast<Int_t>(fBinFilesVec.size())) {
            return fBinFilesVec[fCurrentBinIndex];
        }

        // 4. Formatted pattern containing float ("%f", "%g", "%.3f", etc.)
        if (fCovFilePath.Contains("%") && (fCovFilePath.Contains("%f") || fCovFilePath.Contains("%g") || fCovFilePath.Contains("%."))) {
            Double_t center = ExtractBinCenter(binName);
            if (fCovFilePath.Contains("%s")) {
                return Form(fCovFilePath.Data(), binName.Data(), center);
            }
            return Form(fCovFilePath.Data(), center);
        }

        // 5. Formatted pattern containing "%s" or "%d"
        if (fCovFilePath.Contains("%s") && !binName.IsNull()) {
            return Form(fCovFilePath.Data(), binName.Data());
        }
        if (fCovFilePath.Contains("%d")) {
            return Form(fCovFilePath.Data(), fCurrentBinIndex);
        }

        // 5. Configured directory mode (e.g. SetCovarianceDir("outBins/", "HSMinuit2"))
        if (!fCovDir.IsNull()) {
            TString dir = fCovDir;
            if (!dir.EndsWith("/")) dir += "/";

            TString mini = fMinimiserName.IsNull() ? "HSMinuit2" : fMinimiserName;

            if (!binName.IsNull()) {
                // Check standard BruFit output path: dir + binName + "/Results" + mini + ".root"
                TString candidate = dir + binName + "/Results" + mini + ".root";
                if (!gSystem->AccessPathName(candidate)) return candidate;

                // Check dir + binName + "/" + baseName (if user passed a file name)
                if (!fCovFilePath.IsNull()) {
                    candidate = dir + binName + "/" + gSystem->BaseName(fCovFilePath);
                    if (!gSystem->AccessPathName(candidate)) return candidate;
                }

                return dir + binName + "/Results" + mini + ".root";
            } else {
                // Single bin
                TString candidate = dir + "Results" + mini + ".root";
                return candidate;
            }
        }

        // 6. Automatic detection from fCovFilePath when binName is active
        if (!binName.IsNull() && !fCovFilePath.IsNull()) {
            // Case 6a: fCovFilePath is a directory
            if (fCovFilePath.EndsWith("/") || gSystem->OpenDirectory(fCovFilePath)) {
                TString dir = fCovFilePath;
                if (!dir.EndsWith("/")) dir += "/";

                TString mini = fMinimiserName.IsNull() ? fMatrixName : fMinimiserName;
                if (mini.IsNull() || mini == "PosteriorCovariance") mini = "HSMinuit2";

                TString cand1 = dir + binName + "/Results" + mini + ".root";
                if (!gSystem->AccessPathName(cand1)) return cand1;

                TString cand2 = dir + binName + "/ResultsHSMinuit2.root";
                if (!gSystem->AccessPathName(cand2)) return cand2;

                TString cand3 = dir + binName + "/ResultsBruMcmcCovariance.root";
                if (!gSystem->AccessPathName(cand3)) return cand3;

                return dir + binName + "/Results" + mini + ".root";
            }

            // Case 6b: fCovFilePath is formatted as "<dir>/<file>.root"
            TString dir = gSystem->DirName(fCovFilePath);
            TString base = gSystem->BaseName(fCovFilePath);
            if (dir != "." && dir != fCovFilePath) {
                TString candidate = dir + "/" + binName + "/" + base;
                if (!gSystem->AccessPathName(candidate)) {
                    return candidate;
                }
            }
        }

        // 7. Fallback to fCovFilePath directly (single bin or global matrix across all bins)
        return fCovFilePath;
    }

    TString BruMcmcFixedCovariance::ResolveMatrixName(const TString& binName) const {
        // 1. Explicit mapping by bin name
        if (!binName.IsNull() && fBinMatricesMap.count(binName)) {
            return fBinMatricesMap.at(binName);
        }

        // 2. Explicit mapping by integer bin index
        if (fBinIdxMatricesMap.count(fCurrentBinIndex)) {
            return fBinIdxMatricesMap.at(fCurrentBinIndex);
        }

        // 3. Formatted pattern containing float
        if (fMatrixName.Contains("%") && (fMatrixName.Contains("%f") || fMatrixName.Contains("%g") || fMatrixName.Contains("%."))) {
            Double_t center = ExtractBinCenter(binName);
            return Form(fMatrixName.Data(), center);
        }

        // 4. Formatted pattern "%s"
        if (fMatrixName.Contains("%s") && !binName.IsNull()) {
            return Form(fMatrixName.Data(), binName.Data());
        }

        // 5. Formatted pattern "%d"
        if (fMatrixName.Contains("%d")) {
            return Form(fMatrixName.Data(), fCurrentBinIndex);
        }

        return fMatrixName;
    }

    Double_t BruMcmcFixedCovariance::ExtractBinCenter(const TString& binName) const {
        if (fCurrentBinCenter != 0.0) return fCurrentBinCenter;
        if (binName.IsNull()) return 0.0;

        for (int i = 0; i < binName.Length(); ++i) {
            if (binName[i] >= '0' && binName[i] <= '9') {
                return TString(binName(i, binName.Length() - i)).Atof();
            }
        }
        return 0.0;
    }

    void BruMcmcFixedCovariance::SetInitValues(const TString& filePath, Double_t scale, const TString& histPrefix) {
        fUseInitValues = kTRUE;
        fInitValueFile = filePath;
        fInitValueScale = scale;
        fInitHistPrefix = histPrefix;
    }

    TString BruMcmcFixedCovariance::ResolveInitFilePath(const TString& binName) const {
        if (!binName.IsNull() && fBinNameInitFiles.count(binName)) {
            return fBinNameInitFiles.at(binName);
        }
        if (fBinIdxInitFiles.count(fCurrentBinIndex)) {
            return fBinIdxInitFiles.at(fCurrentBinIndex);
        }

        Double_t center = ExtractBinCenter(binName);

        if (fInitValueFile.Contains("%") && (fInitValueFile.Contains("%f") || fInitValueFile.Contains("%g") || fInitValueFile.Contains("%."))) {
            if (fInitValueFile.Contains("%s")) {
                return Form(fInitValueFile.Data(), binName.Data(), center);
            }
            return Form(fInitValueFile.Data(), center);
        }
        if (fInitValueFile.Contains("%s") && !binName.IsNull()) {
            return Form(fInitValueFile.Data(), binName.Data());
        }
        if (fInitValueFile.Contains("%d")) {
            return Form(fInitValueFile.Data(), fCurrentBinIndex);
        }

        if (!binName.IsNull()) {
            TString dir = gSystem->DirName(fInitValueFile);
            TString base = gSystem->BaseName(fInitValueFile);
            if (dir != "." && dir != fInitValueFile) {
                TString cand = dir + "/" + binName + "/" + base;
                if (!gSystem->AccessPathName(cand)) return cand;
            }
        }

        return fInitValueFile;
    }

    void BruMcmcFixedCovariance::ApplyInitValues(Setup& setup) {
        TString binName = setup.GetName();

        // 1. Check explicit overrides
        if (!binName.IsNull() && fBinNameInitVals.count(binName)) {
            for (const auto& kv : fBinNameInitVals.at(binName)) {
                auto* var = dynamic_cast<RooRealVar*>(setup.ParsAndYields().find(kv.first));
                if (var) var->setVal(kv.second);
            }
        }
        if (fBinIdxInitVals.count(fCurrentBinIndex)) {
            for (const auto& kv : fBinIdxInitVals.at(fCurrentBinIndex)) {
                auto* var = dynamic_cast<RooRealVar*>(setup.ParsAndYields().find(kv.first));
                if (var) var->setVal(kv.second);
            }
        }

        TString resolvedPath = ResolveInitFilePath(binName);
        if (resolvedPath.IsNull()) return;

        Double_t center = ExtractBinCenter(binName);

        std::cout << "\n*** Phase 0: Loading Per-Bin Initial Values ***" << std::endl;
        std::cout << "--> Target Bin  : " << (binName.IsNull() ? "(Single Bin)" : binName.Data()) 
                  << " (Idx=" << fCurrentBinIndex << ", Center=" << center << ")" << std::endl;
        std::cout << "--> Init File   : " << resolvedPath << std::endl;
        std::cout << "--> Init Scale  : " << fInitValueScale << std::endl;

        std::unique_ptr<TFile> file(TFile::Open(resolvedPath, "READ"));
        if (!file || file->IsZombie()) {
            std::cerr << "BruMcmcFixedCovariance::ApplyInitValues - ERROR: Cannot open initial values file: " 
                      << resolvedPath << std::endl;
            return;
        }

        std::vector<std::string> paramNames;
        TObjString* paramNamesObj = dynamic_cast<TObjString*>(file->Get("paramNames"));
        if (paramNamesObj) {
            std::stringstream ss(paramNamesObj->GetString().Data());
            std::string name;
            while (std::getline(ss, name, ',')) {
                size_t first = name.find_first_not_of(" \t\r\n");
                size_t last = name.find_last_not_of(" \t\r\n");
                if (first != std::string::npos && last != std::string::npos) {
                    paramNames.push_back(name.substr(first, (last - first + 1)));
                }
            }
        } else {
            for (auto* obj : setup.Parameters()) {
                paramNames.push_back(obj->GetName());
            }
        }

        int count = 0;
        for (const auto& name : paramNames) {
            if (name == "Yld_Moments") continue;

            TString histName = fInitHistPrefix + TString(name.c_str());
            TH1* h1 = dynamic_cast<TH1*>(file->Get(histName));
            if (!h1) {
                h1 = dynamic_cast<TH1*>(file->Get(name.c_str()));
            }
            if (!h1) continue;

            Double_t val = 0.0;
            if (h1->GetNbinsX() == 1) {
                val = h1->GetBinContent(1);
            } else {
                Int_t targetBin = -1;
                if (center >= h1->GetXaxis()->GetXmin() && center <= h1->GetXaxis()->GetXmax()) {
                    targetBin = h1->FindBin(center);
                } else if (fCurrentBinIndex + 1 <= h1->GetNbinsX()) {
                    targetBin = fCurrentBinIndex + 1;
                } else {
                    targetBin = 1;
                }
                val = h1->GetBinContent(targetBin);
            }

            if (std::isnan(val) || std::isinf(val)) continue;
            val *= fInitValueScale;

            auto* var = dynamic_cast<RooRealVar*>(setup.ParsAndYields().find(name.c_str()));
            if (var) {
                if (var->hasMin() && val < var->getMin()) {
                    std::cout << "BruMcmcFixedCovariance - WARNING: Initial value " << val << " for " << name.c_str() 
                              << " is below min (" << var->getMin() << "), clamping to min." << std::endl;
                    val = var->getMin();
                }
                if (var->hasMax() && val > var->getMax()) {
                    std::cout << "BruMcmcFixedCovariance - WARNING: Initial value " << val << " for " << name.c_str() 
                              << " is above max (" << var->getMax() << "), clamping to max." << std::endl;
                    val = var->getMax();
                }
                var->setVal(val);
                count++;
            }
        }
        std::cout << "BruMcmcFixedCovariance::ApplyInitValues - Applied " << count 
                  << " initial parameter values." << std::endl;
    }

    void BruMcmcFixedCovariance::Run(Setup& setup, RooAbsData& fitdata) {
        fData = &fitdata;
        fSetup = &setup;
        
        // CRITICAL FIX: Reset iteration phase tracker for multi-bin runs
        ResetNIter();

        // 0. Apply per-bin initial values if configured on minimizer
        if (fUseInitValues || !fInitValueFile.IsNull() || !fBinIdxInitVals.empty() || !fBinNameInitVals.empty() || !fBinIdxInitFiles.empty() || !fBinNameInitFiles.empty()) {
            ApplyInitValues(setup);
        }
        
        InitModel();

        auto activePars = fSetup->NonConstParsAndYields();
        ConfigureSampleCounts(activePars.size());

        // Reset per-chain cached state and locked Beta factor
        fCachedBetaVal = -1.0;
        fLastBetaFactor = 1.0;
        fMeanNLL = 1e12;
        fSigmaNLL = 0.0;
        fMinNLL = 1e12;
        fMaxRhat = BruMappedRhat::kConvergenceFailure;
        fMinESS = 0.0;
        fMeanESS = 0.0;
        fWasRescued = kFALSE;
        fPhase2EndParams.reset();
        
        // Reset proposal state and counters for clean per-bin execution
        _propSeq.ResetCounter();
        _propCov.Reset();

        _propSeq.SetCyclicParameters(fCyclicPars);
        _propCov.SetCyclicParameters(fCyclicPars);
        _propSeq.SetScale(fNorm);
        _propCov.SetScale(fNorm);
        _propSeq.SetAcceptanceRange(fMinAcc, fMaxAcc);
        _propSeq.SetTargetAccept(fTargetAcc);
        _propCov.SetAcceptanceRange(fMinAcc, fMaxAcc);
        _propCov.SetTargetAccept(fTargetAcc);
        
        // Apply Gibbs block size from configuration
        _propSeq.SetGibbsBlockSize(_NGibbs);
        _propCov.SetGibbsBlockSize(_NGibbs);

        // CRITICAL: Ensure the yield mask is configured before any matrix tuning operations
        _propCov.SetYields(fSetup->Yields());
        _propCov.TuneCovarianceStep(kFALSE);

        // 1. Run Burn-in 
        // ExecutePhase1_BurnIn internally calls ChangeNIter(), grabbing _fNumItersVec[0]
        if (_doSeq) {
            if (!ExecutePhase1_BurnIn(10, 4)) {
                std::cerr << "BruMcmcFixedCovariance::Run - FATAL: Phase 1 Burn-in failed for bin " 
                          << setup.GetName() << "." << std::endl;
                return;
            }
        }

        // 2. Resolve, Load and Align Matrix for the current bin
        TString binName = setup.GetName();
        TString resolvedPath = ResolveFilePath(binName);
        TString resolvedMatrixName = ResolveMatrixName(binName);
        TString resolvedListName = fListName.IsNull() ? (resolvedMatrixName + "_Names") : fListName;
        if (resolvedListName.Contains("%s") && !binName.IsNull()) {
            resolvedListName = Form(resolvedListName.Data(), binName.Data());
        }

        std::cout << "\n*** Phase 2: Loading & Aligning External Covariance Matrix ***" << std::endl;
        std::cout << "--> Target Bin  : " << (binName.IsNull() ? "(Single Bin)" : binName.Data()) << std::endl;
        std::cout << "--> Cov File    : " << resolvedPath << std::endl;
        std::cout << "--> Matrix Name : " << resolvedMatrixName << std::endl;

        if (!_covReader.Load(resolvedPath, resolvedMatrixName, resolvedListName, binName)) {
            std::cerr << "BruMcmcFixedCovariance::Run - FATAL: Failed to load covariance matrix for bin '"
                      << binName << "' from " << resolvedPath << std::endl;
            return;
        }

        if (!_covReader.AlignAndValidate(activePars)) {
            std::cerr << "BruMcmcFixedCovariance::Run - FATAL: Matrix parameter alignment failed for bin '"
                      << binName << "'." << std::endl;
            return;
        }

        TMatrixDSym covMat = _covReader.GetMatrix();

        // 3. Apply Shrinkage
        if (_shrinkage > 0.0) {
            std::cout << "--> Applying dimensional shrinkage factor of " << _shrinkage << " to off-diagonals." << std::endl;
            for(int i = 0; i < covMat.GetNrows(); i++) {
                for(int j = 0; j < covMat.GetNcols(); j++) {
                    if (i != j) covMat(i, j) *= (1.0 - _shrinkage);
                }
            }
        }

        _propCov.SetCovariance(covMat, activePars);
        SaveStepInfo();
        fTreeMCMC = nullptr;
        SetTag("");
        SetupBasicUsage();
        SetProposalFunction(_propCov);

        // Snapshot parameters after burn-in and covariance alignment as the baseline
        // so that trial chains during Phase 3 tuning and Phase 4 start from a clean baseline.
        RooArgSet allParsAndYields(fSetup->ParsAndYields());
        fPhase2EndParams.reset(dynamic_cast<RooArgSet*>(allParsAndYields.snapshot()));

        // Determine official Phase 4 iteration count
        Int_t covIters = 10000;
        if (_fNumItersVec.size() >= 3) {
            covIters = _fNumItersVec[2];
        } else if (_fNumItersVec.size() >= 2) {
            covIters = _fNumItersVec[1];
        } else if (!_fNumItersVec.empty()) {
            covIters = _fNumItersVec[0];
        }

        // Ensure _fNumItersVec has at least 3 elements so ExecutePhase4_Official picks up covIters
        if (_fNumItersVec.size() < 3) {
            Int_t burnIters = _fNumItersVec.empty() ? 1000 : _fNumItersVec[0];
            _fNumItersVec = {burnIters, burnIters, covIters};
        } else {
            _fNumItersVec[2] = covIters;
        }
        SetNumIters(covIters);

        // 3. Tune & Run
        // If acceptance tuning or diagnostic tuning (Mapped R-hat + ESS) was requested:
        if (fTuneCovStep || _tuneCovStep || _tuneMode == McmcTuneMode::kMappedRhat) {
            if (fTuneCovStep || _tuneCovStep) {
                std::cout << "--> Executing Standard Acceptance Tuning..." << std::endl;
                ExecuteTuning_Acceptance(activePars, 8);
            }
            if (_tuneMode == McmcTuneMode::kMappedRhat) {
                std::cout << "--> Executing Diagnostic Tuning (R-hat + ESS)..." << std::endl;
                ExecuteTuning_MappedRhat(activePars, _rhatMaxRetries);
            }
        }
        
        // 4. Official Run
        Bool_t phase4Success = ExecutePhase4_Official();
        if (!phase4Success) {
            std::cerr << "BruMcmcFixedCovariance::Run - WARNING: Official Phase 4 chain failed or was aborted." << std::endl;
        }

        if (fTreeMCMC != nullptr) {
            CalculateChainNLLStats();

            std::cout << "\n*** Calculating Sub-Set Diagnostics (R-hat & ESS) ***" << std::endl;
            BruMappedRhat diagHelper;
            std::vector<RooArgList> paramGroups = BuildDiagnosticGroups(activePars);
            
            Double_t maxRhat = 0.0;
            Double_t minESS = 1e9;
            Double_t sumESS = 0.0;
            Int_t nEssGroups = 0;
            
            std::vector<Double_t> rhatVals(paramGroups.size());
            std::vector<Double_t> essVals(paramGroups.size());

            for (size_t i = 0; i < paramGroups.size(); ++i) {
                std::pair<Double_t, Double_t> res = diagHelper.CalculateDiagnostics(fTreeMCMC, paramGroups[i]);
                rhatVals[i] = res.first;
                essVals[i] = res.second;
                
                if (res.first > maxRhat) maxRhat = res.first;
                if (res.second < minESS) minESS = res.second;
                sumESS += res.second;
                nEssGroups++;
                
                TString groupName = (i == 0 && fSetup->Yields().getSize() > 0) ? "Yields" : Form("Physics_Block_%zu", i);
                std::cout << " -> " << groupName << " [" << paramGroups[i].getSize() << " pars]" 
                          << " | R-hat: " << Form("%.4f", rhatVals[i]) 
                          << " | ESS: " << Form("%.1f", essVals[i]) << std::endl;
            }

            fMaxRhat = maxRhat;
            fMinESS  = (nEssGroups > 0) ? minESS : 0.0;
            fMeanESS = (nEssGroups > 0) ? (sumESS / nEssGroups) : 0.0;

            TMatrixDSym finalCovMat = MakeMcmcCovarianceMatrix(fTreeMCMC, fNumBurnInSteps, kTRUE, 0.0, 0.0);
            fLastPosteriorCov.ResizeTo(finalCovMat.GetNrows(), finalCovMat.GetNcols());
            fLastPosteriorCov = finalCovMat;
            fLastRhatVals = rhatVals;
            fLastEssVals  = essVals;

            WriteDiagnosticsAndCovariance(finalCovMat, rhatVals, essVals);
        }

        fCurrentBinIndex++;
    }
  
} // namespace FIT
} // namespace HS
