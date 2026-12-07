import pyarrow.compute as pc, re, sys, subprocess, os, requests, pyarrow.parquet as pq, pandas as pd
base="https://sra-pub-metadata-us-east-1.s3.amazonaws.com"
keys=re.findall(r"<Key>(sra/metadata/[^<]+)</Key>",requests.get(base+"/?list-type=2&prefix=sra/metadata/").text)
cols=['acc','sra_study','experiment','sample_acc','biosample','sample_name','library_name','instrument','mbytes','mbases','avgspotlen','center_name','bioproject']
res=[]
for k in keys:
    subprocess.run(["curl","-s","-o","/tmp/m.parquet",f"{base}/{k}"],check=True)
    pf=pq.ParquetFile("/tmp/m.parquet")
    for i in range(pf.metadata.num_row_groups):
        t=pf.read_row_group(i,columns=['sra_study']).column(0)
        import pyarrow.compute as pc
        if pc.any(pc.equal(t,'SRP296025')).as_py():
            tb=pf.read_row_group(i,columns=cols); tb=tb.filter(pc.equal(tb['sra_study'],'SRP296025')); res.append(tb.to_pandas())
    print(k, sum(len(x) for x in res), flush=True)
pd.concat(res).to_csv("meta/SRP296025_runs.tsv",sep="\t",index=False)
