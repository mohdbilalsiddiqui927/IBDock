"""Parse Table_S3a-i docx files into s3_new.pkl (input of grid_stats.py). Usage: python build_s3_pkl.py <docx folder> <out.pkl>"""
import docx,glob,re,sys,numpy as np,pandas as pd
d,out=sys.argv[1],sys.argv[2]
M={"a":(16,42),"b":(16,1),"c":(16,123),"d":(8,42),"e":(8,1),"f":(8,123),"g":(32,42),"h":(32,1),"i":(32,123)}
rows=[]
num=lambda v: float(v) if re.match(r"^-?\d+(\.\d+)?$",v) else np.nan
for f in glob.glob(d+"/*.docx"):
    k=re.search(r"S3([a-i])_",f).group(1); ex,seed=M[k]
    for r in list(docx.Document(f).tables[0].rows)[1:]:
        c=[x.text.strip() for x in r.cells]
        if not re.match(r"^[0-9A-Z]{4}$",c[1]): continue
        rows.append(dict(ex=ex,seed=seed,pdb=c[1],proto=c[2],score=num(c[3]),top1=num(c[4]),best=num(c[5]),cb_top1=num(c[6]),cb_best=num(c[7])))
df=pd.DataFrame(rows); print(len(df)); df.to_pickle(out)
