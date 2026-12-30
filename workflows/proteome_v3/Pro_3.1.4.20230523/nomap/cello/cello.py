#!/usr/bin/env python3
import requests
from requests_toolbelt import MultipartEncoder
import re
import os.path
import os
import sys
import math
import time

#爬取相应的cello信息
def extract_cello(species, file):
    filename = os.path.split(file)[1]
    header = {
        'User-agent': 'Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/112.0.0.0 Safari/537.36',
        'Content-Type': 'multipart/form-data; boundary=----WebKitFormBoundaryAH3Bbgly9zFV09bo'
    }

    m = MultipartEncoder(
        fields={'species': species, 'seqtype': 'prot',
                'fasta': '>1086005|Genbank|Outer membrane/Extracellular (Autotransporter)|major ring-forming surface protein'
                         ' precursor\nMTKISDVQEKNFLKRKEKSSSLRNRKFFQPLIATTLAFSLASSFVNAADAGNAGQAPVNAEGITVTVNQANKTATVSGNNGNATFT'
                         'FTNGANTTVNGTADPAVTAPNIEVNIANTVNNFTVDGKPANQANQNLGAEGKPVNLNFDFGGIASSGTAKTFTLNLGGAGNANALTGNLNILGAGNA'
                         'TLNTNTNGSIASGGPVINVNKDATFNATFSGGATMTGNIVTGNTKETSGTGTNNITFDGPKQIPHNGSLIKDGTAVTGQADPATVLTGNISTYGGIN'
                         'NVTFEKGTMKGDIIAGNATGQSLGMNVVTFKEQGVHYTGNVIASGTGGVNNTLNFGNATVDATNGGNTLIIQNSGITFNNTNGVNNSPTLTHATITP'
                         'AAAGGDPANQATVFQGNIKSAYQGVNTLNFYNFAKLEGTPANKANPAPAANITATNNGANNIVFTDGGLVNANLTSTLDQGINTLVMNTNNIVTNPI'
                         'LLTGNVVTNTPGWAGSNTLLFQNNGTSSTGGNAMQTLTNQVAYVGNIVANGGSVQAIFSNTYWAPTNLKDLKEQAGGLNAAGAAGANARANAQAKSQ'
                         'QIQGYLDKFNGNSANATGNLTATNGGTATLVLRNTTTLANLPRQAAQYNVTVGGNNSSANIVLEAPVNASATITYGGYYLGGNGTSNYVWNGSQNTS'
                         'SVNLIFANADNRGTPTLNGATGSSTLVSDAFGGQFRNDLGAGKVLGVTYQNGIQMSLSDKNVTLQGQNGLYSGSFMAFFKDAILAKIAKVDSNAEFA'
                         'TQGIPLNVSLVKSGNGTSSPGSGGNSFVNNITLEGVAVGSITALTNKQATGTNGMNNTSGIVNLVLKSDSVLLGTIAGENQKGLTMNMQLNQGAKLI'
                         'LQNSGAGTGGDVALNNLTIASGNNGNGNNGAAVTFQGGSVSFDKNQANDYTALQNNTVIDLATGGGSNNVPSRTWFNLLTVGQANSSNTTTASDGQQ'
                         'ASGLGGNNALFKVYVNADANQGNGAGGGRGNATLNGQNSFNGSGLYGNIYSDRVIVYQTQEQHFCDRISPNPRQWKSYGVRYHGGGTERAGNVAVAT'
                         'VKNEGGQASVNFTTVGSVIGFDVFDAKLTAVKTNAYGKVETNNANNAGNSTPAPGLGSIPGLGGTGGTSSGNGTGGSQDQANAQDYTTYFISQAVAN'
                         'TSEANQLATATALASNYYLYLANIDSLNKRMGELRSNPRSNGFWMRMFNGMQTTKFALQTTSIYTTVQAGWDHVFGSEGGNDFLGFAVAYAGAAMSS'
                         'EKKEQLVNGAQKGVKSSGGNAFEISLYNSYVQDGAASSTDFKYGFYSDSVAKFSFLWNKLTMFGEDSSPNMQNFGFTFSQEIGYRFLLGNHNEWYIT'
                         'PQGQVALGYFNQSNIKQTLGSHWLKGEQSSIFTVQGRIGSNFGYRFNQFTEDKGWASELYLGLWYIGDYISGGNLTLVSDLGSVNTLRTLSSTGRFA'
                         'FNIGTNFVVKDNHRFYFDFERSFGGKIITDYQFNIGYRYNFGENRKYVSLLAGSMKDTIKKDDKKENKEETEEIE',
                'file': (filename, open(file, 'rb'), 'text/html; charset=ISO-8859-1'),
                'Submit': 'Submit'}
    )
    response = requests.post('http://cello.life.nctu.edu.tw/cgi/main.cgi', data=m,
                             headers={'Content-Type': m.content_type})
    return response.text

#获取fasta文件的类
class DataBase:

    def __init__(self, filename):
        self.filename = filename

    #返回读取的文件
    def read_table(self):
        L = []
        with open(self.filename, 'r') as f:
            for line in f:
                L.append(line)
        return L

    #获取蛋白id在数据库中的行位置
    def return_id_row(self):
        L = []
        for num, line in enumerate(self.read_table()):
            if '>' in line:
                L.append(num)
        return L

    # 获取蛋白id
    def return_id(self):
        L = []
        data = self.read_table()  # 读取的数据库，按行存储的
        id_num = self.return_id_row()  # 返回蛋白名称的行数
        for i in range(0, len(id_num)):
            L.append(data[id_num[i]].strip())
        return L

    #获取序列信息
    def return_sequence(self):
        L = []
        data = self.read_table()  #读取的数据库，按行存储的
        id_num = self.return_id_row() #返回蛋白名称的行数
        for i in range(0, len(id_num) - 1):
            #每个蛋白的序列
            seq = ''.join([data[j].strip().replace('*','') for j in range(id_num[i] + 1, id_num[i + 1])])
            L.append(seq)
        L.append(''.join([data[i].strip().replace('*', '') for i in range(id_num[len(id_num) - 1] + 1, len(data))]))
        return L

#获取fasta文件的批次,并提交文件到cello网站获取相应的结果每500条提交一次，中间间隔2分钟
def get_result(path, species):
    af = DataBase(os.path.join(path, 'all.fasta'))
    ids = af.return_id()
    seqs = af.return_sequence()
    num = math.floor(len(ids)/100)
    for i in range(num):
        with open(os.path.join(path, 'a.fasta'), 'w') as f:
            for j in range(i*100, (i+1)*100):
                f.write(ids[j] + '\n')
                f.write(seqs[j] + '\n')
        response = extract_cello(species, os.path.join(path, 'a.fasta'))
        with open(os.path.join(path, 'cello_result.txt'), 'a+') as f:
            r1 = re.compile('.+<code>').sub('', response)
            r2 = re.compile('</code>.+\n</body>\n</html>$').sub('', r1)
            f.write(r2)
        time.sleep(60)
    if not num == len(ids)/100:
        with open(os.path.join(path, 'a.fasta'), 'w') as f:
            for i in range(num * 100, len(ids)):
                f.write(ids[i] + '\n')
                f.write(seqs[i] + '\n')
        response = extract_cello(species, os.path.join(path, 'a.fasta'))
        with open(os.path.join(path, 'cello_result.txt'), 'a+') as f:
            r1 = re.compile('.+<code>').sub('', response)
            r2 = re.compile('</code>.+\n</body>\n</html>$').sub('', r1)
            f.write(r2)

if __name__ == "__main__":
    print(sys.argv)
    path = sys.argv[1]
    species = sys.argv[2]
    get_result(path, species)
