#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Jul 28 15:55:47 2025

@author: mabin
"""

import pandas as pd 
import numpy as np
from scipy.stats import pearsonr
import argparse
from rpy2.robjects import r as Rcode
from rpy2.robjects.packages import importr as Rrequire


parser = argparse.ArgumentParser()

parser.add_argument('index',help="Strain sequence index location.")

parser.add_argument('out',help="Output location.")
parser.add_argument('methy_info',help="Pan-Methylome location.")
parser.add_argument('motif_info',help="Motif information for each strain.")


args = parser.parse_args()



seq_index = args.index

NGS_info = list(pd.read_csv(seq_index,header = None)[0])


##pos
total_gene_coverage = []
for i in range(len(NGS_info)):
    total_gene_coverage.append([NGS_info[i],[]])


methy_info = pd.read_table(args.methy_info,header=None)
motif_info = pd.read_table(args.motif_info)

methy_info = methy_info[methy_info[4] == len(NGS_info)].reset_index(drop=True)


for i in range(len(methy_info)):
    # print(i)
    if pd.isna(methy_info[7][i]):
        continue
    for j in range(len(NGS_info)):
        if NGS_info[j] in methy_info[7][i].split(','):
            total_gene_coverage[j][1].append(1)
        else:
            if list(motif_info[(motif_info['Gene']==methy_info[0][i]) &(motif_info['motif_location'] == methy_info[1][i])][NGS_info[j]])[0] == 1 :
                total_gene_coverage[j][1].append(0)
            else:
                total_gene_coverage[j][1].append(0)
                

distance_matrix = np.zeros([len(NGS_info),len(NGS_info)])

cor_vector = []
for i in range(len(total_gene_coverage)):
    for j in range(len(total_gene_coverage)):
        distance_matrix[i,j] = pearsonr(total_gene_coverage[i][1], total_gene_coverage[j][1])[0]
        cor_vector.append(distance_matrix[i,j])

distance_matrix= 1-distance_matrix

dis_out_location =  args.out + 'phyloepi_dis.csv'
np.savetxt(dis_out_location, distance_matrix,delimiter=',')




Rrequire('ape')


Rcode("epi_distance <- read.csv('%s',header = F)" % dis_out_location)

Rcode("tip_label <-read.csv('%s',header = F)" % seq_index)

Rcode("epi_distance<-as.dist(epi_distance)" )

Rcode("total_clust <- hclust(epi_distance,method = 'average')")

Rcode("total_clust <- as.phylo(total_clust)")

Rcode("total_clust$tip.label <- tip_label$V1")

tree_out_location = args.out + 'phyloepi.treefile'

Rcode("write.tree(file = '%s',total_clust)"%tree_out_location)























