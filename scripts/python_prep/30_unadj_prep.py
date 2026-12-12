# NOTE (reference only): data-preparation step (clumping, harmonisation). Needs the raw public GWAS files, which are NOT in this repository.
# <PROJECT_ROOT> must be set to a local working directory before running; the harmonised outputs are provided in data/.
#!/usr/bin/env python3
# v4: unadjusted (no BMI adjustment) MRI liver fat GWAS (Liu Y et al. eLife 2021, GCST90016673, UKB EUR n=32,858) sensitivity analysis prep.
# single-process streaming; 1000G EUR exact clumping via per-chromosome timeout subprocesses
import gzip, pickle, json, os, subprocess, math, statistics as st
import numpy as np, pandas as pd
R="<PROJECT_ROOT>"; M=f"{R}/mvmr_subtype"; H=f"{R}/heart_rhythm_letter"; O=f"{H}/unadj_v4"; os.makedirs(O,exist_ok=True)
F=f"{H}/data_unadj/GCST90016673_buildGRCh37.tsv.gz"; N=32858
def log(*a): print(*a,flush=True)
union=pickle.load(open(f"{M}/exposure_effects_union_v3.pkl","rb"))
Dset=pd.read_csv(f"{H}/final_python_results/MVMR_IVs_D_PDFF_BMI_SBP_ApoB.csv").rsid
pdff_adj_iv=set(pd.read_csv(f"{H}/final_python_results/subtype_snp_table.csv").rsid)
cov_iv=set(Dset)-pdff_adj_iv
log("Model D covariate IVs",len(cov_iv))
# 1. stream unadjusted file: significant hits + effects for covariate IVs
sig=[]; covrows={}; ratios=[]
with gzip.open(F,"rt") as f:
    h=f.readline().rstrip("\n").split("\t"); ix={k:i for i,k in enumerate(h)}
    for k,line in enumerate(f):
        t=line.rstrip("\n").split("\t")
        try: p=float(t[ix["p_value"]]); eaf=float(t[ix["effect_allele_frequency"]]); b=float(t[ix["beta"]]); se=float(t[ix["standard_error"]])
        except ValueError: continue
        rs=t[ix["variant_id"]]
        if k<300000 and 0.05<eaf<0.95: ratios.append(se*math.sqrt(2*eaf*(1-eaf)*N))
        row=(rs,t[ix["chromosome"]],int(t[ix["base_pair_location"]]),t[ix["effect_allele"]].upper(),t[ix["other_allele"]].upper(),b,se,eaf,p)
        if rs in cov_iv: covrows[rs]=row
        if p<5e-8 and 0.01<=eaf<=0.99 and rs.startswith("rs") and len(row[3])==1 and len(row[4])==1: sig.append(row)
cols=["rsid","chr","pos","ea","oa","beta","se","eaf","p"]
sig=pd.DataFrame(sig,columns=cols); log("unadj P<5e-8 SNVs",len(sig),"implied trait SD (median SE*sqrt(2pqN))",round(st.median(ratios),3))
# 2. distance pre-thinning (500 kb) then exact r2<0.001 within 10 Mb using 1000G EUR
sig=sig.sort_values("p"); lead=[]
for r in sig.itertuples():
    if all(not(r.chr==l.chr and abs(r.pos-l.pos)<500_000) for l in lead): lead.append(r)
lead=pd.DataFrame(lead)[cols]; log("prethinned leads",len(lead))
need={}
for r in lead.itertuples(): need.setdefault(str(r.chr),[]).append([r.rsid,int(r.pos)])
json.dump(need,open(f"{M}/need_v4.json","w"))
src=open(f"{M}/fetch_chr3.py").read().replace("need_v3.json","need_v4.json").replace("geno_v3_chr","geno_v4_chr")
open(f"{M}/fetch_chr4.py","w").write(src)
geno={}
for c in need:
    for att in range(3):
        try:
            subprocess.run(["timeout","300","<PROJECT_ROOT>/venv/bin/python3",f"{M}/fetch_chr4.py",c],check=True,capture_output=True); geno.update(pickle.load(open(f"{M}/geno_v4_chr{c}.pkl","rb"))); break
        except Exception as e: log("fetch fail",c,att)
log("genotypes",len(geno),"of",len(lead))
keep=[]
for r in lead.itertuples():
    if r.rsid not in geno: continue
    g=geno[r.rsid][3].astype(float); ok=True
    for k in keep:
        if k.chr==r.chr and abs(k.pos-r.pos)<10_000_000:
            gk=geno[k.rsid][3].astype(float)
            if g.std()>0 and gk.std()>0 and np.corrcoef(g,gk)[0,1]**2>=0.001: ok=False; break
    if ok: keep.append(r)
iv=pd.DataFrame(keep)[cols]; iv["F"]=(iv.beta/iv.se)**2; iv.to_csv(f"{O}/IV_PDFF_unadj.csv",index=False); log("unadjusted IVs",len(iv))
# 3. covariate effects (BMI, SBP, ApoB, TG) for new IVs not in union
newrs=set(iv.rsid)
eff={t:union[t][union[t].rsid.isin(newrs|cov_iv)].copy() for t in ["BMI","SBP","ApoB","TG"]}
miss=newrs-set(union["BMI"].rsid)
log("new IVs missing from covariate union",len(miss))
if miss:
    for t,path in [("BMI",f"{M}/data/GCST90029007.tsv"),("SBP",f"{M}/data/GCST90029011.tsv")]:
        rows=[]
        with open(path) as f:
            h=f.readline().rstrip("\n").split("\t"); ix={k:i for i,k in enumerate(h)}
            for line in f:
                t2=line.split("\t")
                if t2[ix["variant_id"]] in miss: rows.append((t2[ix["variant_id"]],t2[ix["chromosome"]],int(t2[ix["base_pair_location"]]),t2[ix["effect_allele"]],t2[ix["other_allele"]],float(t2[ix["beta"]]),float(t2[ix["standard_error"]]),float(t2[ix["effect_allele_frequency"]]),float(t2[ix["p_value"]])))
        eff[t]=pd.concat([eff[t],pd.DataFrame(rows,columns=cols)]); log(t,"added",len(rows))
    pos={(str(r.chr),int(r.pos)):r.rsid for r in iv[iv.rsid.isin(miss)].itertuples()}
    for t,g in [("ApoB","GCST90691568"),("TG","GCST90691583")]:
        rows=[]
        with gzip.open(f"{H}/data/{g}.tsv.gz","rt") as f:
            h=f.readline().rstrip("\n").split("\t"); ix={k:i for i,k in enumerate(h)}
            for line in f:
                t2=line.split("\t"); key=(t2[ix["chromosome"]],int(t2[ix["base_pair_location"]]))
                if key in pos: rows.append((pos[key],key[0],key[1],t2[ix["effect_allele"]],t2[ix["other_allele"]],float(t2[ix["beta"]]),float(t2[ix["standard_error"]]),float(t2[ix["effect_allele_frequency"]]),10**-float(t2[ix["neg_log_10_p_value"]])))
        eff[t]=pd.concat([eff[t],pd.DataFrame(rows,columns=cols)]); log(t,"added",len(rows))
eff["PDFFu"]=pd.concat([iv[cols],pd.DataFrame(list(covrows.values()),columns=cols)]).drop_duplicates("rsid")
pickle.dump(eff,open(f"{O}/exposure_effects_unadj.pkl","wb"))
# 4. outcome rows for new IVs (single pass per file)
oc=pd.read_csv(f"{M}/outcome_rows_union_v3.csv",dtype={"chr":str}); oc=oc[oc.outcome!="FinnGenR13_I9_AVBLOCK"]
need_o=newrs-set(oc.rsid); log("new IVs needing outcome rows",len(need_o)); rows=[]
if need_o:
    with gzip.open(f"{R}/data/finngen/finngen_R12_I9_AVBLOCK.gz","rt") as f:
        h=f.readline().rstrip("\n").split("\t"); ix={k:i for i,k in enumerate(h)}
        for line in f:
            t=line.rstrip("\n").split("\t")
            for rs in t[ix["rsids"]].split(","):
                if rs in need_o: rows.append((rs,t[0],int(t[1]),t[3],t[2],float(t[ix["beta"]]),float(t[ix["sebeta"]]),float(t[ix["af_alt"]]),float(t[ix["pval"]]),"FinnGenR12_I9_AVBLOCK"))
    for g,label in [("GCST90475953","MVP_AVB_GCST90475953"),("GCST90475960","MVP_PPM_GCST90475960"),("GCST90475980","MVP_SSS_GCST90475980")]:
        with gzip.open(f"{R}/data/{g}/{g}.tsv.gz","rt") as f:
            h=f.readline().rstrip("\n").split("\t"); ix={k:i for i,k in enumerate(h)}
            for line in f:
                t=line.rstrip("\n").split("\t")
                if t[ix["rsid"]] not in need_o: continue
                try: o=float(t[ix["odds_ratio"]]); lo=float(t[ix["ci_lower"]]); hi=float(t[ix["ci_upper"]]); p=float(t[ix["p_value"]]); eaf=float(t[ix["effect_allele_frequency"]])
                except ValueError: continue
                rows.append((t[ix["rsid"]],t[0],int(t[1]),t[2],t[3],np.log(o),(np.log(hi)-np.log(lo))/(2*1.959964),eaf,p,label))
        log(label,"done")
oc=pd.concat([oc,pd.DataFrame(rows,columns=cols+["outcome"])]); oc.to_csv(f"{O}/outcome_rows_unadj.csv",index=False)
log("PREP4 DONE")
