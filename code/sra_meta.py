import re, requests, pyarrow.parquet as pq, fsspec, pandas as pd, concurrent.futures as cf
base="https://sra-pub-metadata-us-east-1.s3.amazonaws.com"
keys=re.findall(r"<Key>(sra/metadata/[^<]+)</Key>",requests.get(base+"/?list-type=2&prefix=sra/metadata/").text)
cols=['acc','sra_study','experiment','sample_acc','biosample','sample_name','library_name','instrument','mbytes','mbases','avgspotlen','center_name','attributes','datastore_filetype']
def scan(k):
    fs=fsspec.filesystem("https")
    with fs.open(f"{base}/{k}",block_size=2**20, cache_type="none") as f:
        pf=pq.ParquetFile(f); res=[]
        for i in range(pf.metadata.num_row_groups):
            t=pf.read_row_group(i,columns=['sra_study']).column(0).to_pylist()
            if 'SRP296025' in t:
                d=pf.read_row_group(i,columns=cols).to_pandas()
                res.append(d[d.sra_study=='SRP296025'])
    return pd.concat(res) if res else None
with cf.ThreadPoolExecutor(2) as ex:
    r=[x for x in ex.map(scan,keys) if x is not None]
df=pd.concat(r); df.to_csv("meta/SRP296025_runs.tsv",sep="\t",index=False); print(len(df))
