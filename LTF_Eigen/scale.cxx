// This macro scales all the histos in one file by a cerntain factor
// Specify the input file and the output file
// In this case, the macro is used to scale ttbar samples to the NNLO cross section

// Merge 4 files with respective k factors
void scale_histos_in_file(const string& outfile, const string& infile1, double k1, const string& infile2, double k2, const string& infile3, double k3, const string& infile4, double k4) {
    TFile* fin1 = TFile::Open(infile1.c_str(), "READ");
    TFile* fin2 = TFile::Open(infile2.c_str(), "READ");
    TFile* fin3 = TFile::Open(infile3.c_str(), "READ");
    TFile* fin4 = TFile::Open(infile4.c_str(), "READ");
    TFile* fout = TFile::Open(outfile.c_str(), "RECREATE");

    TIter next(fin1->GetListOfKeys());
    TKey* key;
    while ((key = (TKey*)next())) {
        TString fullname = key->GetName();
	TString histname = gSystem->BaseName(fullname);
        //cout << "Key name " << fullname << " and hist name " << histname << endl;
        TH1D* h1 = fin1->Get<TH1D>(key->GetName());
	TH1D* h2 = fin2->Get<TH1D>(key->GetName());
	TH1D* h3 = fin3->Get<TH1D>(key->GetName());
	TH1D* h4 = fin4->Get<TH1D>(key->GetName());
	h1->Scale(k1);
	h2->Scale(k2);
	h3->Scale(k3);
	h4->Scale(k4);

        h1->Add(h2);
        h1->Add(h3);
        h1->Add(h4);

	fout->cd();
        h1->SetName(histname);
        h1->Write();
    }
    fout->Close();
    fin4->Close();
    fin3->Close();
    fin2->Close();
    fin1->Close();
}

// Merge 3 files with respective k factors
void scale_histos_in_file(const string& outfile, const string& infile1, double k1, const string& infile2, double k2, const string& infile3, double k3) {
    TFile* fin1 = TFile::Open(infile1.c_str(), "READ");
    TFile* fin2 = TFile::Open(infile2.c_str(), "READ");
    TFile* fin3 = TFile::Open(infile3.c_str(), "READ");
    TFile* fout = TFile::Open(outfile.c_str(), "RECREATE");

    TIter next(fin1->GetListOfKeys());
    TKey* key;
    while ((key = (TKey*)next())) {
        TString fullname = key->GetName();
	TString histname = gSystem->BaseName(fullname);
	//cout << "Key name " << fullname << " and hist name " << histname << endl;
	TH1D* h1 = fin1->Get<TH1D>(key->GetName());
        TH1D* h2 = fin2->Get<TH1D>(key->GetName());
        TH1D* h3 = fin3->Get<TH1D>(key->GetName());
 	h1->Scale(k1);
	h2->Scale(k2);
        h3->Scale(k3);
 
        h1->Add(h2);
        h1->Add(h3);
 
	fout->cd();
        h1->SetName(histname);
        h1->Write();
    }
    fout->Close();
    fin3->Close();
    fin2->Close();
    fin1->Close();
}

// Merge 2 files with respective k factors
void scale_histos_in_file(const string& outfile, const string& infile1, double k1, const string& infile2, double k2) {
    TFile* fin1 = TFile::Open(infile1.c_str(), "READ");
    TFile* fin2 = TFile::Open(infile2.c_str(), "READ");
    TFile* fout = TFile::Open(outfile.c_str(), "RECREATE");

    TIter next(fin1->GetListOfKeys());
    TKey* key;
    while ((key = (TKey*)next())) {
        TString fullname = key->GetName();
        TString histname = gSystem->BaseName(fullname);
        //cout << "Key name " << fullname << " and hist name " << histname << endl;
        TH1D* h1 = fin1->Get<TH1D>(key->GetName());
        TH1D* h2 = fin2->Get<TH1D>(key->GetName());
	h1->Scale(k1);
	h2->Scale(k2);
        h1->Add(h2);
        fout->cd();
        h1->SetName(histname);
        h1->Write();
    }
    fout->Close();
    fin2->Close();
    fin1->Close();
}

// Scale single file with k factor
void scale_histos_in_file(const string& outfile, const string& infile1, double kfactor) {
    TFile* fin1 = TFile::Open(infile1.c_str(), "READ");
    TFile* fout = TFile::Open(outfile.c_str(), "RECREATE");

    TIter next(fin1->GetListOfKeys());
    TKey* key;
    while ((key = (TKey*)next())) {
        TString fullname = key->GetName();
        TString histname = gSystem->BaseName(fullname);
        //cout << "Key name " << fullname << " and hist name " << histname << endl;
        TH1D* h1 = fin1->Get<TH1D>(key->GetName());
        h1->Scale(kfactor);
        fout->cd();
        h1->SetName(histname);
        h1->Write();
    }
    fout->Close();
    fin1->Close();
}

void mergeFiles(const char* output, const char* input1, const char* input2)
{
   TString cmd = Form("hadd -f \"%s\" \"%s\" \"%s\"", output, input1, input2);
   int rc = gSystem->Exec(cmd);

   if (rc != 0) {
      Error("mergeFiles", "hadd failed with exit code %d", rc);
      return;
   }
   Info("mergeFiles", "Merged %s and %s into %s", input1, input2, output);
}


void scale() {
  scale_histos_in_file("files/template_169.scaled.root",
		       "files/user.johessle.mc15_13TeV.411044.WbWb_singlelepton.topmass_4_templates.root", 1.1432756178,
		       "files/user.johessle.mc15_13TeV.411052.WbWb_singlelepton.topmass_4_templates.root", 1.1432777556,
		       "files/user.johessle.mc15_13TeV.602030.WbWb_singlelepton.topmass_4_templates.root", 1.0878615694,
		       "files/user.johessle.mc15_13TeV.602031.WbWb_singlelepton.topmass_4_templates.root", 1.0868881684);

  scale_histos_in_file("files/template_171.scaled.root",
                       "files/user.johessle.mc15_13TeV.411045.WbWb_singlelepton.topmass_4_templates.root", 1.142952736,
                       "files/user.johessle.mc15_13TeV.411053.WbWb_singlelepton.topmass_4_templates.root", 1.1429693207,
		       "files/user.johessle.mc15_13TeV.602034.WbWb_singlelepton.topmass_4_templates.root", 1.0979769243,
		       "files/user.johessle.mc15_13TeV.602035.WbWb_singlelepton.topmass_4_templates.root", 1.0970530274);

  scale_histos_in_file("files/template_172.scaled.root",
                       "files/user.johessle.mc15_13TeV.411046.WbWb_singlelepton.topmass_4_templates.root", 1.1427731914,
                       "files/user.johessle.mc15_13TeV.411054.WbWb_singlelepton.topmass_4_templates.root", 1.1428200338,
		       "files/user.johessle.mc15_13TeV.602038.WbWb_singlelepton.topmass_4_templates.root", 1.1011547421,
		       "files/user.johessle.mc15_13TeV.602039.WbWb_singlelepton.topmass_4_templates.root", 1.100183492);

  scale_histos_in_file("files/template_172_25.scaled.root",
                       "files/user.johessle.mc15_13TeV.411047.WbWb_singlelepton.topmass_4_templates.root", 1.1427310157,
                       "files/user.johessle.mc15_13TeV.411055.WbWb_singlelepton.topmass_4_templates.root", 1.1427640811,
		       "files/user.johessle.mc15_13TeV.602042.WbWb_singlelepton.topmass_4_templates.root", 1.1017594833,
		       "files/user.johessle.mc15_13TeV.602043.WbWb_singlelepton.topmass_4_templates.root", 1.1007535052);
		       
  scale_histos_in_file("files/template_172_75.scaled.root",
                       "files/user.johessle.mc15_13TeV.411048.WbWb_singlelepton.topmass_4_templates.root", 1.1426459389,
                       "files/user.johessle.mc15_13TeV.411056.WbWb_singlelepton.topmass_4_templates.root", 1.1426754829,
                       "files/user.johessle.mc15_13TeV.602046.WbWb_singlelepton.topmass_4_templates.root", 1.1027070043,
		       "files/user.johessle.mc15_13TeV.602047.WbWb_singlelepton.topmass_4_templates.root", 1.1017231582);
  
  scale_histos_in_file("files/template_173.scaled.root",
                       "files/user.johessle.mc15_13TeV.411049.WbWb_singlelepton.topmass_4_templates.root", 1.1426018633,
                       "files/user.johessle.mc15_13TeV.411057.WbWb_singlelepton.topmass_4_templates.root", 1.1426419926,
		       "files/user.johessle.mc15_13TeV.602050.WbWb_singlelepton.topmass_4_templates.root", 1.1030811029,
		       "files/user.johessle.mc15_13TeV.602051.WbWb_singlelepton.topmass_4_templates.root", 1.1020931492);
  
  scale_histos_in_file("files/template_174.scaled.root",
                       "files/user.johessle.mc15_13TeV.411050.WbWb_singlelepton.topmass_4_templates.root", 1.1424337664,
                       "files/user.johessle.mc15_13TeV.411058.WbWb_singlelepton.topmass_4_templates.root", 1.1424718678,
		       "files/user.johessle.mc15_13TeV.602054.WbWb_singlelepton.topmass_4_templates.root", 1.103745753,
		       "files/user.johessle.mc15_13TeV.602055.WbWb_singlelepton.topmass_4_templates.root", 1.1027420626);
  
  scale_histos_in_file("files/template_176.scaled.root",
                       "files/user.johessle.mc15_13TeV.411051.WbWb_singlelepton.topmass_4_templates.root", 1.1420582568,
                       "files/user.johessle.mc15_13TeV.411059.WbWb_singlelepton.topmass_4_templates.root", 1.142119039,
		       "files/user.johessle.mc15_13TeV.602058.WbWb_singlelepton.topmass_4_templates.root", 1.1015892732,
		       "files/user.johessle.mc15_13TeV.602059.WbWb_singlelepton.topmass_4_templates.root", 1.1005890017);
  cout<<"Still fine -1"<<endl;

  // Nominal predictions with m_t = 172.5 GeV
  scale_histos_in_file("files/ttbar.172_5.scaled.root",
                       "files/user.johessle.mc15_13TeV.410470.WbWb_singlelepton.nominal_weights.root", 1.1426887924);

  scale_histos_in_file("files/tW.172_5.scaled.root",
		       "files/user.johessle.mc15_13TeV.601352.WbWb_singlelepton.nominal_weights.root", 1.1022461915,
		       "files/user.johessle.mc15_13TeV.601353.WbWb_singlelepton.nominal_weights.root", 1.1023193781,
		       "files/user.johessle.mc15_13TeV.601354.WbWb_singlelepton.nominal_weights.root", 1.1013314024,
		       "files/user.johessle.mc15_13TeV.601355.WbWb_singlelepton.nominal_weights.root", 1.1012971141);

    cout<<"Still fine 0"<<endl;

  // Combine nominal tt and tW samples
    //scale_histos_in_file("files/template_172_5.scaled.root",
    //		       "files/ttbar.172_5.scaled.root", 1.0,
    //		       "files/tW.172_5.scaled.root", 1.0);

  cout<<"Still fine 0"<<endl;

  // Herwig systematic
  scale_histos_in_file("files/template_uncertainty_herwig.root",
		       "files/user.johessle.mc15_13TeV.411233.WbWb_singlelepton.topmass_systematics.root", 1.142094090255427,
		       "files/user.johessle.mc15_13TeV.411234.WbWb_singlelepton.topmass_systematics.root", 1.142094090255427,
		       "files/user.johessle.mc15_13TeV.602235.WbWb_singlelepton.topmass_systematics.root", 1.101450080560031,
		       "files/user.johessle.mc15_13TeV.602236.WbWb_singlelepton.topmass_systematics.root", 1.102460725705547);

  // Hdamp
  scale_histos_in_file("files/template_uncertainty_hdamp.root",
                       "files/user.johessle.mc15_13TeV.410480.WbWb_singlelepton.topmass_systematics.root", 1.142735768903993,
		       "files/user.johessle.mc15_13TeV.410482.WbWb_singlelepton.topmass_systematics.root", 1.142735768903993,
		       "files/user.johessle.mc15_13TeV.601460.WbWb_singlelepton.topmass_systematics.root", 1.1022768341163713,
		       "files/user.johessle.mc15_13TeV.601462.WbWb_singlelepton.topmass_systematics.root", 1.1013277040164435);

  // pthard
  scale_histos_in_file("files/template_uncertainty_pthard.root",
		       "files/user.johessle.mc15_13TeV.601491.WbWb_singlelepton.topmass_systematics.root", 1.1420628072914527,
		       "files/user.johessle.mc15_13TeV.601497.WbWb_singlelepton.topmass_systematics.root", 1.1420628072914527,
		       "files/user.johessle.mc15_13TeV.602689.WbWb_singlelepton.topmass_systematics.root", 1.1012971141293781,
		       "files/user.johessle.mc15_13TeV.602690.WbWb_singlelepton.topmass_systematics.root", 1.102246191482264);

  // recoilToTop
  scale_histos_in_file("files/template_uncertainty_recoilToTop.root",
		       "files/user.johessle.mc15_13TeV.601356.WbWb_singlelepton.topmass_systematics.root", 1.1420628072914527,
		       "files/user.johessle.mc15_13TeV.601357.WbWb_singlelepton.topmass_systematics.root", 1.1420628072914527,
		       "files/tW.172_5.scaled.root", 1.0);
		       

  // A14VarUp
  scale_histos_in_file("files/template_uncertainty_A14Var1Up.root",
		       "files/user.johessle.mc15_13TeV.411369.WbWb_singlelepton.topmass_systematics.root", 1.1426574768083968,
		       "files/user.johessle.mc15_13TeV.411371.WbWb_singlelepton.topmass_systematics.root", 1.142673134369262,
		       "files/tW.172_5.scaled.root", 1.0);
  cout<<"Still fine 1"<<endl;
  // A14VarDown
  scale_histos_in_file("files/template_uncertainty_A14Var1Down.root",
		       "files/user.johessle.mc15_13TeV.411370.WbWb_singlelepton.topmass_systematics.root", 1.1426574768083968,
		       "files/user.johessle.mc15_13TeV.411372.WbWb_singlelepton.topmass_systematics.root", 1.1426887923592364,
		       "files/tW.172_5.scaled.root", 1.0);

  // b quark fragmentation
  scale_histos_in_file("files/template_uncertainty_bquark_frag.root",
		       "files/user.johessle.mc15_13TeV.600638.WbWb_singlelepton.topmass_systematics.root", 1.1420628072914527,
		       "files/user.johessle.mc15_13TeV.600639.WbWb_singlelepton.topmass_systematics.root", 1.14207844855922,
		       "files/tW.172_5.scaled.root", 1.0);

  // lineshape
  scale_histos_in_file("files/template_uncertainty_lineshape.root",
		       "files/user.johessle.mc15_13TeV.603012.WbWb_singlelepton.topmass_systematics.root", 1.1391,
		       "files/user.johessle.mc15_13TeV.603013.WbWb_singlelepton.topmass_systematics.root", 1.1391,
		       "files/tW.172_5.scaled.root", 1.0);

  // Color reconnnection 0
  scale_histos_in_file("files/template_uncertainty_CR0.root",
                       "files/user.johessle.mc15_13TeV.411000.WbWb_singlelepton.topmass_systematics.root", 1.1426887923592364,
                       "files/user.johessle.mc15_13TeV.411001.WbWb_singlelepton.topmass_systematics.root", 1.1426887923592364,
	               "files/tW.172_5.scaled.root", 1.0);

  // Color reconnnection 1
  scale_histos_in_file("files/template_uncertainty_CR1.root",
                       "files/user.johessle.mc15_13TeV.411002.WbWb_singlelepton.topmass_systematics.root", 1.1427201096265844,
                       "files/user.johessle.mc15_13TeV.411003.WbWb_singlelepton.topmass_systematics.root", 1.1427201096265844,
	               "files/tW.172_5.scaled.root", 1.0);
  
  // Color reconnnection 2
  scale_histos_in_file("files/template_uncertainty_CR2.root",
                       "files/user.johessle.mc15_13TeV.411004.WbWb_singlelepton.topmass_systematics.root", 1.1426887923592364,
                       "files/user.johessle.mc15_13TeV.411005.WbWb_singlelepton.topmass_systematics.root", 1.1426887923592364,
	               "files/tW.172_5.scaled.root", 1.0);

  cout<<"Still fine 2"<<endl;

  // FSR uncertainty was evaluated with weight variations, use these files for an alternative evaluation
  // FSR Up
  scale_histos_in_file("files/ttbar.FsrUp.scaled.root",
                       "files/user.johessle.mc15_13TeV.601670.WbWb_singlelepton.topmass_systematics.root", 1.1420628072914527,
                       "files/user.johessle.mc15_13TeV.601672.WbWb_singlelepton.topmass_systematics.root", 1.1420628072914527);
  // FSR Down
  scale_histos_in_file("files/ttbar.FsrDown.scaled.root",
		       "files/user.johessle.mc15_13TeV.601669.WbWb_singlelepton.topmass_systematics.root", 1.1420628072914527,
		       "files/user.johessle.mc15_13TeV.601671.WbWb_singlelepton.topmass_systematics.root", 1.0);

  // DR vs. DS
  scale_histos_in_file("files/template_uncertainty_DS.root",
		       "files/user.johessle.mc15_13TeV.601627.WbWb_singlelepton.topmass_systematics.root", 1.1034732272069465,
		       "files/user.johessle.mc15_13TeV.601631.WbWb_singlelepton.topmass_systematics.root", 1.1278944074643,
		       "files/ttbar.172_5.scaled.root", 1.0);

  cout<<"Still fine 3"<<endl;

  // NNLO reweighting, no need to reweight this
//scale_histos_in_file("files/template_uncertainty_nnlo_reweighting.root",
//		       "files/ttbar.TopPtShape.root", 1.0,
//		       "files/tW.172_5.scaled.root",  1.0);

  mergeFiles("files/template_172_5.scaled.root", "files/ttbar.172_5.scaled.root", "files/tW.172_5.scaled.root");
  mergeFiles("files/template_uncertainty_nnlo_reweighting.root", "files/ttbar.TopPtShape.root", "files/tW.172_5.scaled.root");
  
}
