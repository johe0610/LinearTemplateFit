cd ./files

# Templates
for mass in 169 171 172 172_25 172_5 172_75 173 174 176; do
    hadd template_${mass}.scaled.root ttbar.${mass}.scaled.root tW.${mass}.root
done

# Systematic uncertainties

# Herwig
hadd template_uncertainty_herwig.root ttbar.Herwig.scaled.root user.johessle.mc15_13TeV.602235.WbWb_singlelepton.topmass_systematics.root user.johessle.mc15_13TeV.602236.WbWb_singlelepton.topmass_systematics.root
# tW dilepton samples processed but not needed: user.johessle.mc15_13TeV.602235.WbWb_singlelepton.topmass_systematics.root user.johessle.mc15_13TeV.602235.WbWb_singlelepton.topmass_systematics.root

# Hdamp
hadd template_uncertainty_hdamp.root ttbar.Hdamp.scaled.root user.johessle.mc15_13TeV.601460.WbWb_singlelepton.topmass_systematics.root user.johessle.mc15_13TeV.601462.WbWb_singlelepton.topmass_systematics.root
# tW dilepton samples processed but not needed: user.johessle.mc15_13TeV.601456.WbWb_singlelepton.topmass_systematics.root user.johessle.mc15_13TeV.601458.WbWb_singlelepton.topmass_systematics.root

# pTHard, ME matching
hadd template_uncertainty_pthard.root ttbar.PtHard.scaled.root  user.johessle.mc15_13TeV.602689.WbWb_singlelepton.topmass_systematics.root user.johessle.mc15_13TeV.602690.WbWb_singlelepton.topmass_systematics.root
# tW dilepton samples processed but not needed: user.johessle.mc15_13TeV.602691.WbWb_singlelepton.topmass_systematics.root user.johessle.mc15_13TeV.602692.WbWb_singlelepton.topmass_systematics.root

# recoilToTop
hadd template_uncertainty_recoilToTop.root ttbar.RecoilToTop.scaled.root tW.172_5.root
# no tW samples available, use default

# A14VarUp (Underlying event)
hadd template_uncertainty_A14Var1Up.root ttbar.A14VarUp.scaled.root tW.172_5.root
# no tW samples available, use default

# A14VarUp (Underlying event)
hadd template_uncertainty_A14Var1Down.root ttbar.A14VarDown.scaled.root tW.172_5.root
# no tW samples available, use default

# B quark fragmentation A14Varrb
hadd template_uncertainty_bquark_frag.root ttbar.BquarkFragmentation.scaled.root tW.172_5.root
# no tW samples available, use default

# Lineshape
hadd template_uncertainty_lineshape.root ttbar.Lineshape.scaled.root tW.172_5.root
# no tW samples available, use default

# Color reconnection 0
hadd template_uncertainty_CR0.root ttbar.CR0.scaled.root tW.172_5.root
# No tW samples, only t channel, use default

# Color reconnection 1
hadd template_uncertainty_CR1.root ttbar.CR1.scaled.root tW.172_5.root
# No tW samples, only t channel, use default

# Color reconnection 2
hadd template_uncertainty_CR2.root ttbar.CR2.scaled.root tW.172_5.root
# No tW samples, only t channel, use default

# DR vs. DS
hadd template_uncertainty_DS.root ttbar.172_5.scaled.root user.johessle.mc15_13TeV.601627.WbWb_singlelepton.topmass_systematics.root user.johessle.mc15_13TeV.601631.WbWb_singlelepton.topmass_systematics.root
# Use nominal ttbar sample
# tW dilepton samples processed but not needed: user.johessle.mc15_13TeV.601624.WbWb_singlelepton.topmass_systematics.root user.johessle.mc15_13TeV.601628.WbWb_singlelepton.topmass_systematics.root

# FSR variation samples only available for ttbar. For tW only weight variations are available.
# Treat this uncertainty in the dedicated script that writes out theory uncertainties
#ttbar.FsrUp.scaled.root
#ttbar.FsrDown.scaled.root

# ttbar NNLO reweighting
hadd template_uncertainty_nnlo_reweighting.root ttbar.TopPtShape.root tW.172_5.root
# NNLO reweighting only available for ttbar sample, use default tW

cd ..
