import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import gseapy as gp


#sbcl2 data
fa = sys.argv[1]
df = pd.read_csv(fa, index_col=0)
#print(df)


#wm3211 data
fb = sys.argv[2]
bf = pd.read_csv(fb, index_col=0)
#print(bf)

#thresholds
padj_cut = 0.05
lfc_cut = 1
gsea_fdr = 0.25
run_gsea = True

#Volcano plot
for data, name in [(df, 'Sbcl-2'), (bf, 'WM3211')]:
    data = data.copy()
    data['neg_log10_padj'] = -np.log10(data['padj'])

    data['significant'] = np.select(
        [(data['padj'] < padj_cut) & (data['log2FoldChange'] > lfc_cut),
         (data['padj'] < padj_cut) & (data['log2FoldChange'] < -lfc_cut)],
        ['Up', 'Down'], default='Not significant')

    plt.figure()
    sns.scatterplot(data=data, x='log2FoldChange', y='neg_log10_padj',
                hue='significant',s=5, legend=False, palette={'Up': 'red', 'Down': 'blue','Not significant': 'grey'})

    top_down = data[data['log2FoldChange'] < 0].nsmallest(5, 'padj')
    top_up = data[data['log2FoldChange'] > 0].nsmallest(5, 'padj')
    top = pd.concat([top_down, top_up])
    for gene, row in top.iterrows():
        plt.text(row['log2FoldChange'], row['neg_log10_padj'], row['gene_name'], fontsize=7)

    plt.axhline(-np.log10(padj_cut), color='grey', linestyle='--')
    plt.axvline(lfc_cut, color='grey', linestyle='--')
    plt.axvline(-lfc_cut, color='grey', linestyle='--')

    plt.xlabel(f'log2 fold change ({name} vs normal)')
    plt.ylabel('-log10(adjusted p-value)')
    plt.title(f'{name} vs normal melanocytes')
    plt.savefig(f'volcano_{name}.png', dpi=300, bbox_inches='tight')
    plt.close()


#gsea
if run_gsea:
    for data, name in [(df, 'Sbcl-2'), (bf, 'WM3211')]:
        rnk = data[['gene_name', 'stat']].dropna().drop_duplicates('gene_name')
        gsea = gp.prerank(rnk=rnk, gene_sets='KEGG_2021_Human',permutation_num=1000,
                          seed=6, threads=4, outdir=f'gsea_{name}')

#enrichment plot
        gsea.plot(terms = 'PI3K-Akt signaling pathway', ofname=f'enrichment_{name}.png')
        res = gsea.res2d.copy()
        res ['NES'] = res['NES'].astype(float)
        res ['FDR q-val'] = res['FDR q-val'].astype(float)
        sig = res[res['FDR q-val'] < gsea_fdr].sort_values('NES')
        top = pd.concat([sig.head(10), sig.tail(10)]).drop_duplicates('Term')
        colors = ['red' if n > 0 else 'blue' for n in top['NES']]

#gsea plot
        plt.figure()
        plt.barh(top['Term'], top['NES'], color=colors)
        plt.axvline(0, color='black')
        plt.xlabel('Normalized enrichment score (NES)')
        plt.title(f'GSEA: {name} vs normal (FDR < {gsea_fdr})')
        plt.tight_layout()
        plt.savefig(f'gsea_bars_{name}.png', dpi=300, bbox_inches='tight')
        plt.close()


