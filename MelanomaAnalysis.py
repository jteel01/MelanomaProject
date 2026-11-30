from pylab import *
import numpy as np
import pandas as pd
import sys
from sklearn.decomposition import PCA
import seaborn as sns


file = sys.argv[1]
df = pd.read_csv(file, sep='\t')
df.info()
print("Data from data.csv",df,sep='\n',end='\n\n')

#Keep only the sample columns and log2-transform for PCA
df1 = df[df.columns[2:]]
print(df1)


new = np.log2(df1+1).T
print(new)

#Run PCA and plot PC1 vs PC2, colored by group
pca = PCA(n_components=2)
scores = pca.fit_transform(new)
print(scores)
print(scores.shape)

x = new.index
labels = x.str.split("_").str[0]
print(labels)

df2 = pd.DataFrame(scores, index=x, columns= ['PC1','PC2'])
df2['group'] = labels
print(df2)


pc1_vr = round(pca.explained_variance_ratio_[0] * 100)
pc2_vr = round(pca.explained_variance_ratio_[1] * 100)

sns.scatterplot(data=df2,x ='PC1', y='PC2', hue='group')
plt.xlabel(f'PC1 ({pc1_vr}%)')
plt.ylabel(f'PC2 ({pc2_vr}%)')
plt.title('PCA of Normal vs Primary vs Metastatic Melanoma')
plt.savefig('pca_plot.png', dpi=300, bbox_inches='tight')
plt.show()

#Heatmap of the 50 most variable genes
df_name = df.set_index('gene_name')
samples = df_name[df_name.columns[1:]]
log_h = np.log2(samples + 1)

top_genes = log_h.var(axis=1).sort_values(ascending=False).head(50).index
top50 = log_h.loc[top_genes]

figure(figsize=(6, 12))
pcolor(top50)
gci().set_cmap(cm.RdYlGn)
colorbar()
xticks(arange(len(top50.columns)) + 0.5, top50.columns, rotation=90)
yticks(arange(len(top50.index)) + 0.5, top50.index)
axis('tight')
ylim([len(top50.index), 0])
xlabel('Sample')
ylabel('Gene')
title('Top 50 most variable genes')
savefig('heatmap.png', dpi=150, bbox_inches='tight')
show()

#Bar graph of c-jun raw counts by group 
plt.figure()
bp_samples = samples.loc['JUN']
sns.barplot(x=labels, y= bp_samples)
plt.xlabel('Cell Type')
plt.ylabel('JUN (c-Jun)')
plt.title('c-Jun Expression by Cell Type')
plt.savefig('bar_plot2.png', dpi=300, bbox_inches='tight')
plt.show()




