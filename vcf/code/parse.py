import gzip, re, sys, os, glob
import pandas as pd
root = sys.argv[1]; out = sys.argv[2]
rows = []
pat = re.compile(r'Sample(?P<sample>[A-Z]+[0-9]*[a-z]*(?:IS)?)_(?P<assay>[A-Z]+)2_(?P<site>ST\d+)_(?P<ng>\d+)ng_LIB(?P<rep>\d+)\.vcf\.gz')
def fl(x):
    try: return float(x)
    except: return float('nan')
for f in sorted(glob.glob(f'{root}/*/*/Sample*.vcf.gz')):
    m = pat.search(os.path.basename(f))
    if not m: continue
    d = m.groupdict()
    with gzip.open(f, 'rt', errors='replace') as fh:
        for line in fh:
            if line.startswith('#'): continue
            t = line.rstrip('\n').split('\t')
            chrom, pos, vid, ref, alts, qual, filt, info = t[:8]
            chrom = chrom if chrom.startswith('chr') else 'chr' + chrom
            inf = {}
            for kv in info.split(';'):
                if '=' in kv: k, v = kv.split('=', 1); inf[k] = v
                else: inf[kv] = True
            fmt = dict(zip(t[8].split(':'), t[9].split(':'))) if len(t) > 9 else {}
            alts_l = alts.split(',')
            sf=sr=float('nan'); ad=float('nan'); lseq=rseq=''; hrun=float('nan'); extra={}
            if d['assay'] == 'BRP':
                afs = [fl(fmt.get('FREQ', '0').rstrip('%')) / 100]; dp = fl(fmt.get('DP')); ad=fl(fmt.get('AD'))
                sf, sr = fl(fmt.get('ADF')), fl(fmt.get('ADR')); extra['bq']=fl(fmt.get('ABQ'))
            elif d['assay'] == 'TFS':
                afs = [fl(x) for x in str(inf.get('AF', '0')).split(',')]; dp = fl(inf.get('FDP', inf.get('DP')))
                ad = fl(str(inf.get('FAO','nan')).split(',')[0]); sf=fl(str(inf.get('FSAF','nan')).split(',')[0]); sr=fl(str(inf.get('FSAR','nan')).split(',')[0])
                hrun = fl(str(inf.get('HRUN','nan')).split(',')[0]); extra['qd']=fl(inf.get('QD'))
            elif d['assay'] == 'IDT':
                afs = [fl(inf.get('AF'))]; dp = fl(inf.get('DP')); ad = fl(inf.get('VD'))
                vb = str(inf.get('VARBIAS','nan:nan')).split(':'); sf,sr = fl(vb[0]), fl(vb[-1])
                lseq, rseq = inf.get('LSEQ',''), inf.get('RSEQ','')
                extra.update(msi=fl(inf.get('MSI')), nm=fl(inf.get('NM')), pmean=fl(inf.get('PMEAN')), mq=fl(inf.get('MQ')), bq=fl(inf.get('QUAL')))
            elif d['assay'] == 'ILM':
                afs = [fl(x) for x in str(fmt.get('VF','0')).split(',')]; dp = fl(fmt.get('DP'))
                adl = str(fmt.get('AD','')).split(','); ad = fl(adl[1]) if len(adl)>1 else float('nan')
                extra.update(sb=fl(fmt.get('SB')), nl=fl(fmt.get('NL')), aq=fl(fmt.get('AQ')))
            else:
                afs = [fl(x) for x in str(inf.get('AF', '0')).split(',')]; dp = fl(inf.get('DP')); ad = fl(inf.get('ALTDP'))
                extra.update(ss=bool(inf.get('SS',False)), dp2=fl(inf.get('DP2')), ad2=fl(inf.get('ALTDP2')), score=fl(inf.get('SCORE1')), nged=fl(inf.get('NGED')))
            for i, alt in enumerate(alts_l):
                if alt in ('.', '<NON_REF>'): continue
                af = afs[i] if i < len(afs) else afs[0]
                r = dict(assay=d['assay'], sample=d['sample'], site=d['site'], ng=int(d['ng']), rep=int(d['rep']),
                         chrom=chrom, pos=int(pos), rsid=vid, ref=ref, alt=alt, vaf=af, filt=filt, pas=(filt=='PASS'),
                         dp=dp, ad=ad, sf=sf, sr=sr, lseq=lseq, rseq=rseq, hrun=hrun)
                r.update(extra); rows.append(r)
df = pd.DataFrame(rows)
df.to_csv(out, index=False)
print(len(df), df.columns.tolist())
