// This macro scales all the histos in one file by a cerntain factor
// Specify the input file and the output file
// In this case, the macro is used to scale ttbar samples to the NNLO cross section


void scale_histos_in_file(const string& outfile, const string& infile1, const string& infile2, double kfactor) {
    TFile* fin1 = TFile::Open(infile1.c_str(), "READ");
    TFile* fin2 = TFile::Open(infile2.c_str(), "READ");
    TFile* fout = TFile::Open(outfile.c_str(), "RECREATE");

    TIter next(fin1->GetListOfKeys());
    TKey* key;
    while ((key = (TKey*)next())) {
        TString fullname = key->GetName();
        TString histname = gSystem->BaseName(fullname);
        cout << "Key name " << fullname << " and hist name " << histname << endl;
        TH1D* h1 = fin1->Get<TH1D>(key->GetName());
        TH1D* h2 = fin2->Get<TH1D>(key->GetName());
        h1->Add(h2);
        h1->Scale(kfactor);
        fout->cd();
        h1->SetName(histname);
        h1->Write();
    }
    fout->Close();
    fin2->Close();
    fin1->Close();
}

void scale_histos_in_file(const string& outfile, const string& infile1, double kfactor) {
    TFile* fin1 = TFile::Open(infile1.c_str(), "READ");
    TFile* fout = TFile::Open(outfile.c_str(), "RECREATE");

    TIter next(fin1->GetListOfKeys());
    TKey* key;
    while ((key = (TKey*)next())) {
        TString fullname = key->GetName();
        TString histname = gSystem->BaseName(fullname);
        cout << "Key name " << fullname << " and hist name " << histname << endl;
        TH1D* h1 = fin1->Get<TH1D>(key->GetName());
        h1->Scale(kfactor);
        fout->cd();
        h1->SetName(histname);
        h1->Write();
    }
    fout->Close();
    fin1->Close();
}


void scale() {
  scale_histos_in_file("files/ttbar.169.scaled.root",
		       "files/user.johessle.mc15_13TeV.411044.WbWb_singlelepton.topmass_4_templates.root",
		       "files/user.johessle.mc15_13TeV.411052.WbWb_singlelepton.topmass_4_templates.root",
		       829.3 / 729.77 );
  scale_histos_in_file("files/ttbar.171.scaled.root",
                       "files/user.johessle.mc15_13TeV.411045.WbWb_singlelepton.topmass_4_templates.root",
                       "files/user.johessle.mc15_13TeV.411053.WbWb_singlelepton.topmass_4_templates.root",
                       829.3 / 729.77 );
  scale_histos_in_file("files/ttbar.172.scaled.root",
                       "files/user.johessle.mc15_13TeV.411046.WbWb_singlelepton.topmass_4_templates.root",
                       "files/user.johessle.mc15_13TeV.411054.WbWb_singlelepton.topmass_4_templates.root",
                       829.3 / 729.77 );
  scale_histos_in_file("files/ttbar.172_25.scaled.root",
                       "files/user.johessle.mc15_13TeV.411047.WbWb_singlelepton.topmass_4_templates.root",
                       "files/user.johessle.mc15_13TeV.411055.WbWb_singlelepton.topmass_4_templates.root",
                       829.3 / 729.77 );
  scale_histos_in_file("files/ttbar.172_75.scaled.root",
                       "files/user.johessle.mc15_13TeV.411048.WbWb_singlelepton.topmass_4_templates.root",
                       "files/user.johessle.mc15_13TeV.411056.WbWb_singlelepton.topmass_4_templates.root",
                       829.3 / 729.77 );
  scale_histos_in_file("files/ttbar.173.scaled.root",
                       "files/user.johessle.mc15_13TeV.411049.WbWb_singlelepton.topmass_4_templates.root",
                       "files/user.johessle.mc15_13TeV.411057.WbWb_singlelepton.topmass_4_templates.root",
                       829.3 / 729.77 );
  scale_histos_in_file("files/ttbar.174.scaled.root",
                       "files/user.johessle.mc15_13TeV.411050.WbWb_singlelepton.topmass_4_templates.root",
                       "files/user.johessle.mc15_13TeV.411058.WbWb_singlelepton.topmass_4_templates.root",
                       829.3 / 729.77 );
  scale_histos_in_file("files/ttbar.176.scaled.root",
                       "files/user.johessle.mc15_13TeV.411051.WbWb_singlelepton.topmass_4_templates.root",
                       "files/user.johessle.mc15_13TeV.411059.WbWb_singlelepton.topmass_4_templates.root",
                       829.3 / 729.77 );  

  scale_histos_in_file("files/ttbar.172_5.scaled.root",
                       "files/user.johessle.mc15_13TeV.410470.WbWb_singlelepton.nominal_weights.root",
		       829.3 / 729.77 );


  // Herwig systematic
  scale_histos_in_file("files/ttbar.Herwig.scaled.root",
		       "files/user.johessle.mc15_13TeV.411233.WbWb_singlelepton.topmass_systematics.root",
		       "files/user.johessle.mc15_13TeV.411234.WbWb_singlelepton.topmass_systematics.root",
		       829.3 / 729.77 );

  // Hdamp
  scale_histos_in_file("files/ttbar.Hdamp.scaled.root",
                       "files/user.johessle.mc15_13TeV.410480.WbWb_singlelepton.topmass_systematics.root",
		       "files/user.johessle.mc15_13TeV.410482.WbWb_singlelepton.topmass_systematics.root",
		       829.3 / 729.77 );

  // pthard
  scale_histos_in_file("files/ttbar.PtHard.scaled.root",
		       "files/user.johessle.mc15_13TeV.601491.WbWb_singlelepton.topmass_systematics.root",
		       "files/user.johessle.mc15_13TeV.601497.WbWb_singlelepton.topmass_systematics.root",
                       829.3 / 729.77 );

  // recoilToTop
  scale_histos_in_file("files/ttbar.RecoilToTop.scaled.root",
		       "files/user.johessle.mc15_13TeV.601356.WbWb_singlelepton.topmass_systematics.root",
		       "files/user.johessle.mc15_13TeV.601357.WbWb_singlelepton.topmass_systematics.root",
		       829.3 / 729.77 );

  // A14VarUp
  scale_histos_in_file("files/ttbar.A14VarUp.scaled.root",
		       "files/user.johessle.mc15_13TeV.411369.WbWb_singlelepton.topmass_systematics.root",
		       "files/user.johessle.mc15_13TeV.411371.WbWb_singlelepton.topmass_systematics.root",
		       829.3 / 729.77 );

  // A14VarDown
  scale_histos_in_file("files/ttbar.A14VarDown.scaled.root",
		       "files/user.johessle.mc15_13TeV.411370.WbWb_singlelepton.topmass_systematics.root",
		       "files/user.johessle.mc15_13TeV.411372.WbWb_singlelepton.topmass_systematics.root",
		       829.3 / 729.77 );

  // b quark fragmentation
  scale_histos_in_file("files/ttbar.BquarkFragmentation.scaled.root",
		       "files/user.johessle.mc15_13TeV.600638.WbWb_singlelepton.topmass_systematics.root",
		       "files/user.johessle.mc15_13TeV.600639.WbWb_singlelepton.topmass_systematics.root",
		       829.3 / 729.77 );

  // lineshape
  scale_histos_in_file("files/ttbar.Lineshape.scaled.root",
		       "files/user.johessle.mc15_13TeV.603012.WbWb_singlelepton.topmass_systematics.root",
		       "files/user.johessle.mc15_13TeV.603013.WbWb_singlelepton.topmass_systematics.root",
		       829.3 / 729.77 );

  // Color reconnnection 0
  scale_histos_in_file("files/ttbar.CR0.scaled.root",
                       "files/user.johessle.mc15_13TeV.411000.WbWb_singlelepton.topmass_systematics.root",
                       "files/user.johessle.mc15_13TeV.411001.WbWb_singlelepton.topmass_systematics.root",
                       829.3 / 729.77 );

  // Color reconnnection 1
  scale_histos_in_file("files/ttbar.CR1.scaled.root",
                       "files/user.johessle.mc15_13TeV.411002.WbWb_singlelepton.topmass_systematics.root",
                       "files/user.johessle.mc15_13TeV.411003.WbWb_singlelepton.topmass_systematics.root",
                       829.3 / 729.77 );
  
  // Color reconnnection 2
  scale_histos_in_file("files/ttbar.CR2.scaled.root",
                       "files/user.johessle.mc15_13TeV.411004.WbWb_singlelepton.topmass_systematics.root",
                       "files/user.johessle.mc15_13TeV.411005.WbWb_singlelepton.topmass_systematics.root",
                       829.3 / 729.77 );


  // FSR Up
  scale_histos_in_file("files/ttbar.FsrUp.scaled.root",
                       "files/user.johessle.mc15_13TeV.601670.WbWb_singlelepton.topmass_systematics.root",
                       "files/user.johessle.mc15_13TeV.601672.WbWb_singlelepton.topmass_systematics.root",
                       829.3 / 729.77 );

  // FSR Down
  scale_histos_in_file("files/ttbar.FsrDown.scaled.root",
		       "files/user.johessle.mc15_13TeV.601669.WbWb_singlelepton.topmass_systematics.root",
		       "files/user.johessle.mc15_13TeV.601671.WbWb_singlelepton.topmass_systematics.root",
                       829.3 / 729.77 );

  // NNLO reweighting
  // No need to reweight this
  // files/ttbar.TopPtShape.root
}
