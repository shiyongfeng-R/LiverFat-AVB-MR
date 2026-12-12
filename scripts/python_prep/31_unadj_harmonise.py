# NOTE (reference only): data-preparation step (clumping, harmonisation). Needs the raw public GWAS files, which are NOT in this repository.
# <PROJECT_ROOT> must be set to a local working directory before running; the harmonised outputs are provided in data/.
#!/usr/bin/env python3
import pickle, numpy as np, pandas as pd, os
R="<PROJECT_ROOT>"; H=f"{R}/heart_rhythm_letter"; O=f"{H}/unadj_v4"; B=f"{O}/bundle"; os.makedirs(B+"/harmonised",exist_ok=True)
eff=pickle.load(open(f"{O}/exposure_effects_unadj.pkl","rb")); iv=pd.read_csv(f"{O}/IV_PDFF_unadj.csv")
oc=pd.read_csv(f"{O}/outcome_rows_unadj.csv",dtype={"chr":str})
PAL=[{"A","T"},{"C","G"}]
def al(ref_ea,ref_oa,ea,oa,b):
    ea,oa=str(ea).upper(),str(oa).upper()
    if ea==ref_ea and oa==ref_oa: return b
    if ea==ref_oa and oa==ref_ea: return -b
    return np.nan
OUTS=["FinnGenR12_I9_AVBLOCK","MVP_AVB_GCST90475953","MVP_PPM_GCST90475960","MVP_SSS_GCST90475980"]
pu=eff["PDFFu"].drop_duplicates("rsid").set_index("rsid")
# univariable harmonised files
for o in OUTS:
    d=oc[oc.outcome==o].drop_duplicates("rsid").set_index("rsid"); rows=[]
    for r in iv.itertuples():
        if r.rsid not in d.index: continue
        y=d.loc[r.rsid]; by=al(r.ea,r.oa,y.ea,y.oa,y.beta)
        pal={r.ea,r.oa} in PAL
        if pal and (0.42<r.eaf<0.58): continue
        if not np.isfinite(by): continue
        rows.append(dict(rsid=r.rsid,chr=r.chr,pos=r.pos,ea=r.ea,oa=r.oa,eaf_x=r.eaf,bx=r.beta,sx=r.se,px=r.p,F=r.F,by=by,sy=y.se,py=y.p,eaf_y=y.eaf,palindromic=pal,exposure="PDFFunadj",iv_set="UNADJ",outcome=o))
    pd.DataFrame(rows).to_csv(f"{B}/harmonised/PDFFunadj_UNADJ__{o}.csv",index=False); print(o,len(rows))
# lipid-direction table aligned to liver-fat-raising allele
tab=[]
for r in iv.itertuples():
    s=1 if r.beta>0 else -1; ea,oa=(r.ea,r.oa) if s>0 else (r.oa,r.ea); row=dict(rsid=r.rsid,chr=r.chr,pos=r.pos,liver_fat_raising_allele=ea,PDFF_beta=abs(r.beta),PDFF_p=r.p,F=r.F)
    for t in ["TG","ApoB","BMI","SBP"]:
        e=eff[t].drop_duplicates("rsid").set_index("rsid")
        if r.rsid in e.index: x=e.loc[r.rsid]; row[f"{t}_beta"]=al(ea,oa,x.ea,x.oa,x.beta); row[f"{t}_p"]=x.p
        else: row[f"{t}_beta"]=np.nan; row[f"{t}_p"]=np.nan
    row["subtype"]="Discordant_retention" if ((row["TG_p"]<0.05 and row["TG_beta"]<0) or (row["ApoB_p"]<0.05 and row["ApoB_beta"]<0)) else "Concordant_metabolic"
    tab.append(row)
tab=pd.DataFrame(tab); tab.to_csv(f"{B}/unadj_snp_lipid_table.csv",index=False); print(tab[["rsid","chr","pos","PDFF_beta","TG_beta","TG_p","ApoB_beta","ApoB_p","BMI_beta","BMI_p","subtype"]].round(4).to_string())
# Model D (unadjusted PDFF + BMI + SBP + ApoB)
Dset=pd.read_csv(f"{H}/final_python_results/MVMR_IVs_D_PDFF_BMI_SBP_ApoB.csv").rsid
adj=set(pd.read_csv(f"{H}/final_python_results/subtype_snp_table.csv").rsid)
snps=list(dict.fromkeys(list(iv.rsid)+[x for x in Dset if x not in adj]))
E={t:eff[t].drop_duplicates("rsid").set_index("rsid") for t in ["BMI","SBP","ApoB"]}
rows=[]
for rs in snps:
    if rs not in pu.index: continue
    p=pu.loc[rs]; ea,oa=str(p.ea).upper(),str(p.oa).upper()
    if {ea,oa} in PAL or len(ea)!=1 or len(oa)!=1: continue
    rec=dict(rsid=rs,b_PDFF=p.beta,se_PDFF=p.se); ok=True
    for t in ["BMI","SBP","ApoB"]:
        if rs not in E[t].index: ok=False; break
        x=E[t].loc[rs]; b=al(ea,oa,x.ea,x.oa,x.beta)
        if not np.isfinite(b): ok=False; break
        rec[f"b_{t}"]=b; rec[f"se_{t}"]=x.se
    if not ok: continue
    for o in OUTS:
        d=oc[(oc.outcome==o)&(oc.rsid==rs)]
        if not len(d): continue
        y=d.iloc[0]; by=al(ea,oa,y.ea,y.oa,y.beta)
        if np.isfinite(by): rows.append({**rec,"by":by,"sy":y.se,"outcome":o})
mv=pd.DataFrame(rows)[["rsid","b_PDFF","b_BMI","b_SBP","b_ApoB","se_PDFF","se_BMI","se_SBP","se_ApoB","by","sy","outcome"]]
mv.to_csv(f"{B}/MVMR_harmonised_Dunadj_PDFFunadj_BMI_SBP_ApoB.csv",index=False); print(mv.groupby("outcome").size().to_dict())
