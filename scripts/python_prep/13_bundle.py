# NOTE (reference only): data-preparation step (clumping, harmonisation). Needs the raw public GWAS files, which are NOT in this repository.
# <PROJECT_ROOT> must be set to a local working directory before running; the harmonised outputs are provided in data/.

import pandas as pd, numpy as np, os, shutil, glob
H="<PROJECT_ROOT>/heart_rhythm_letter"; F=H+"/final_python_results"; B=H+"/mac_r_bundle/data"
os.makedirs(B+"/harmonised",exist_ok=True)
OUT={"FinnGenR12_I9_AVBLOCK":"FinnGen R12 AVB","MVP_AVB_GCST90475953":"MVP AVB","META_FinnGenR12+MVP_AVB":"Meta AVB (R12+MVP)","MVP_PPM_GCST90475960":"MVP PPM","MVP_SSS_GCST90475980":"MVP SSS"}
keep=("ALL56","Concordant_metabolic","Discordant_retention","P5e-8")
n=0
for f in glob.glob(F+"/harmonised/*.csv"):
    b=os.path.basename(f)
    if any(f"_{k}__" in b for k in keep) and "FinnGenR13" not in b:
        shutil.copy(f,B+"/harmonised/"+b); n+=1
for f in glob.glob(F+"/MVMR_harmonised_*.csv"):
    d=pd.read_csv(f); d[d.outcome.isin(OUT)].to_csv(B+"/"+os.path.basename(f),index=False)
for f in ["subtype_mr_results.csv","univariable_covariate_mr.csv","mvmr_results.csv","mvmr_conditional_F.csv","subtype_snp_table.csv"]:
    shutil.copy(F+"/"+f,B+"/python_"+f)
pd.DataFrame([("exposure","PDFF",71488),("exposure","ApoB",399003),("exposure","TG",400639),("exposure","BMI",532396),("exposure","SBP",469767),("exposure","T2D",418949),
 ("outcome","FinnGenR12_I9_AVBLOCK",383193),("outcome","FinnGenR13_I9_AVBLOCK",376447),("outcome","MVP_AVB_GCST90475953",439351),("outcome","MVP_PPM_GCST90475960",446012),("outcome","MVP_SSS_GCST90475980",445835)],
 columns=["role","name","N"]).to_csv(B+"/sample_sizes.csv",index=False)
rows=[]
s=pd.read_csv(F+"/subtype_mr_results.csv"); u=pd.read_csv(F+"/univariable_covariate_mr.csv"); m=pd.read_csv(F+"/mvmr_results.csv")
def add(panel,label,b,se,p,o,nsnp):
    rows.append(dict(panel=panel,label=label,outcome=OUT[o],nSNP=nsnp,beta=b,se=se,p=p,OR=np.exp(b),lo=np.exp(b-1.959964*se),hi=np.exp(b+1.959964*se)))
for _,r in s[s.iv_set.isin(["ALL56","Concordant_metabolic","Discordant_retention"])&s.outcome.isin(OUT)].iterrows():
    pan="a Total PDFF" if r.iv_set=="ALL56" else "b PDFF subtypes"
    lab={"ALL56":"PDFF (all IVs)","Concordant_metabolic":"PDFF, metabolic-concordant IVs","Discordant_retention":"PDFF, lipid-retention IVs"}[r.iv_set]
    add(pan,lab,r.ivw_re_beta,r.ivw_re_se,r.ivw_re_p,r.outcome,r.nSNP)
for _,r in u[u.outcome.isin(OUT)].iterrows():
    add("c Covariates (univariable)",r.exposure,r.ivw_re_beta,r.ivw_re_se,r.ivw_re_p,r.outcome,r.nSNP)
for _,r in m[(m.exposure=="PDFF")&m.outcome.isin(OUT)].iterrows():
    add("d PDFF in MVMR","PDFF | model "+r.model,r.beta,r.se_re,r.p_re,r.outcome,r.nSNP)
fi=pd.DataFrame(rows); fi.to_csv(B+"/python_figure1_input.csv",index=False); fi.to_csv(F+"/figure1_input.csv",index=False)
print("harmonised copied",n,"fig rows",len(fi)); print(fi.groupby(["panel","outcome"]).size().unstack())
