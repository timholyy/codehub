import pandas as pd
import os
import sys
import requests
import re
from time import sleep
import math


#查找公共库的蛋白在string数据库中的stringid,文件是protein.aliases.v11.0.txt
def p2s(file, list):
    result = pd.DataFrame({"stringid": ["a"], "source": ["source"], "comefrom": ["c"]})
    reader = pd.read_csv(file, sep='\t', chunksize=50000,
                         names=["stringid", "source", "comefrom"])
    for chunk in reader:
        extract_string = chunk[chunk['source'].isin(list)]
        result = result.append(extract_string)
    result = result[result['stringid'] != 'a'].drop_duplicates(subset="source")
    return result

#通过比对获取的stringid
def pb2s(file):
    result = pd.read_csv(file, header=None, sep='\t', names=["source", "stringid", "pident", "length",
                                                             "mismatch", "gapopen", "qstart", "qend",
                                                             "sstart", "send", "evalue", "bitscore"])
    return result[["stringid", "source"]]


#从protein.info.v11.0.txt中提取stringid所包含的信息
def s2infor(file, stringids):
    result = pd.DataFrame({"stringid": ["a"], "preferred_name": ["a"], "protein_size": [1], "annotation": ["a"]})
    reader = pd.read_csv(file, sep='\t', chunksize=10000,
                         names=["stringid", "preferred_name", "protein_size", "annotation"])
    for chunk in reader:
        extract_string = chunk[chunk['stringid'].isin(stringids)]
        result = result.append(extract_string)
    result = result[result['stringid'] != 'a']
    return result


#从protein.links.detailed.v11.0.txt中提取stringid所包含的互作信息
def s2ppi(file, stringids, species, stringid_dict):
    stringid_dict.index = stringid_dict['stringid']
    result = pd.DataFrame({"protein1": ["a"], "protein2": ["a"], "neighborhood": [1], "fusion": [1], "cooccurence": [1],
                           "coexpression": [1], "experimental": [1], "database": [1], "textmining": [1],
                           "combined_score": [1]})
    reader = reader = pd.read_csv(file, sep=' ', chunksize=100000, names=['protein1', 'protein2', 'neighborhood', 'fusion',
                                                                 'cooccurence', 'coexpression', 'experimental', 'database',
                                                                 'textmining', 'combined_score'])
    for chunk in reader:
        extract_string = chunk[(chunk.protein1.isin(stringids)) & (chunk.protein2.isin(stringids)) &
                               (chunk.combined_score >= 400)]
        result = result.append(extract_string)
    result = result[result['protein1'] != 'a']
    result['preferredName_A'] = list(stringid_dict.loc[list(result['protein1']), 'preferred_name'])
    result['preferredName_B'] = list(stringid_dict.loc[list(result['protein2']), 'preferred_name'])
    result['ncbiTaxonId'] = species
    result['protein1'] = result['protein1'].replace(species + '.', "")
    result['protein2'] = result['protein2'].replace(species + '.', "")
    result = result[['protein1', 'protein2', 'preferredName_A', 'preferredName_B', 'ncbiTaxonId', 'neighborhood',
                     'fusion', 'cooccurence', 'coexpression', 'experimental', 'database', 'textmining', 'combined_score']]
    result.rename(columns={'protein1': 'stringId_A', 'protein2': 'stringId_B'})
    return result


def extract_string_informations(path, species, b):
    # 读取alllist
    L = pd.read_csv(os.path.join(path, 'all_list.txt'), sep='\t', names=["list"])["list"].tolist()
    # 从protein.aliases.v11.0.txt这个文件中提取公共库蛋白所对应的stringid
    # 从protein.info.v11.0.txt中提取string数据库中stringid的注释信息
    if b == "1":
        r_dict = pb2s(os.path.join(path, 'blast_ppi'))
        stringids = list(set(list(r_dict['stringid'])))
        stringid_dict = s2infor('/database/PPIdb/' + species + '/protein.info.v11.0.txt', stringids)
    else:
        if os.path.exists("/database/PPIdb/" + species):
            r_dict = p2s('/database/PPIdb/' + species + '/protein.aliases.v11.0.txt', L)
            # 将提取的stringid形成一个list
            stringids = list(set(list(r_dict['stringid'])))
            stringid_dict = s2infor('/database/PPIdb/' + species + '/protein.info.v11.0.txt', stringids)
        else:
            r_dict = p2s('/database/PPIdb/protein.aliases.v11.0.txt', L)
            # 将提取的stringid形成一个list
            stringids = list(set(list(r_dict['stringid'])))
            stringid_dict = s2infor('/database/PPIdb/protein.info.v11.0.txt', stringids)

    result = pd.merge(r_dict, stringid_dict, on="stringid")

    #读取物种的taxid号，也就是物种的名称
    taxids = {}
    with open(r'/database/PPIdb/species.v11.0.txt', 'r') as f:
        f.readline()
        for line in f:
            taxids[line.split('\t')[0]] = line.split('\t')[2]
    result['ncbiTaxonId'] = str(species)
    result['taxonName'] = taxids[str(species)]
    result['queryIndex'] = result.apply(lambda x: L.index(x[1]), axis=1)
    result = result[['source', 'queryIndex', 'stringid', 'ncbiTaxonId', 'taxonName', 'preferred_name', 'annotation']]
    result.columns = ["queryItem", "queryIndex", "stringId", "ncbiTaxonId", "taxonName", "preferredName", "annotation"]
    result.to_csv(path_or_buf=os.path.join(path, 'p2p_list.txt'), sep='\t', header=True, index=False, quoting=None)


    # 将stringid从protein.links.detailed.v11.0.txt中提取互作信息，形成string_interactions.tsv文件
    if os.path.exists("/database/PPIdb/" + species):
        result_ppi = s2ppi('/database/PPIdb/' + species + '/protein.links.detailed.v11.0.txt', stringids, species,
                           stringid_dict)
    else:
        result_ppi = s2ppi('/database/PPIdb/protein.links.detailed.v11.0.txt', stringids, species,
                           stringid_dict)

    # 形成最后的string_interactions.tsv这个文件
    result_ppi.to_csv(path_or_buf=os.path.join(path, 'string_interactions.tsv'), sep='\t', header=True, index=False, quoting=None)

def test():
    path = sys.argv[1]
    species = sys.argv[2]
    b = sys.argv[3]
    extract_string_informations(path, species, b)


if __name__ == "__main__":
    test()
