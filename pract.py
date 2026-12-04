import pandas as pd
import sys
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


file = sys.argv[1]
df = pd.read_csv(file, sep='\t')
df.info()
print("Data from data.csv",df,sep='\n',end='\n\n')

lookup = dict(zip(df['gene_id'], df['gene_name']))

x = df[df.columns[2:]]
#print(x)
labels = x.columns.str.split("_").str[0]
df1 = pd.DataFrame({
    'Sample':x.columns,
    'Condition':labels
})
print(df1)
df1 = df1.set_index('Sample')
print(df1)

gene_id = df[df.columns[0:1]]
#print(gene_id)

gene_name = df[df.columns[1:2]]
#print(gene_name)


df2 = pd.DataFrame(
    data=x.to_numpy().T.round().astype(int),
    index=x.columns,
    columns=gene_id ['gene_id'].values
)
print(df2)

dds = DeseqDataSet(
    counts=df2,
    metadata=df1,
    design_factors="Condition"
)
dds.deseq2()

stat = DeseqStats(dds, contrast=["Condition", "sbcl2", "normal"])
stat.summary()
res = stat.results_df
print(res.head())
res['gene_name'] = res.index.map(lookup)
res.to_csv('deseq2_sbcl2_vs_normal1.csv')


print((res['padj'] < 0.05).sum())


stat = DeseqStats(dds, contrast=["Condition", "wm3211", "normal"])
stat.summary()
res = stat.results_df
print(res.head())
res['gene_name'] = res.index.map(lookup)
res.to_csv('deseq2_wm3211_vs_normal1.csv')



