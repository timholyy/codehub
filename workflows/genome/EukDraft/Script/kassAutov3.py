#!/PERSONALBIO/Work/Mg/Mg06/software/miniconda3/envs/KASSauto/bin/python3.8 -u
# -*- coding:utf-8 -*-
## Chendl 2022.7.29

# TODO:
# 4、测试是否有同时写queue的bug>无法复现

# *_info
# *_state_free | *_state_busy
# queue

import os   ## 获取路径下的所有文件
import re
import sys
import zmail  ## 访问邮箱
import argparse
from glob import glob
from time import sleep  ## 等待
#from random import random
from uuid import uuid4 as uuid ## 生成全局唯一标识符
from selenium import webdriver    ## 访问浏览器
from selenium.webdriver.common.by import By   ## 标签定位
from selenium.webdriver.common.action_chains import ActionChains   ## 鼠标事件
#from selenium.webdriver.chrome.service import Service

## 邮件池目录路径配置
MAIL_POOL_PATH = "/PERSONALBIO/Work/Mg/Mg06/Chendl/kassAutoMailPool"
## 参考路径：/PERSONALBIO/Work/Mg/Mg06/Chendl/kassAutoMailPool
## 邮件池目录结构说明：/PERSONALBIO/Work/Mg/Mg06/Chendl/kassAutoMailPool/Readme.txt
## 如果需要跨linux账户使用该邮件池，需要将该邮件池及子文件权限递归设置为777

KASS_URL="https://www.genome.jp/kaas-bin/kaas_main"
PHANTOMJS_PATH="/PERSONALBIO/Work/Mg/Mg03/mjw/scripts/KEGG/phantomjs-2.1.1-linux-x86_64/bin/phantomjs"
QUEUE_FILE_NAME = "queue"
QUEUE_FILE_PATH = f"{MAIL_POOL_PATH}/{QUEUE_FILE_NAME}"

class KassTask():
    def __init__(self, faa_path, query_name, gene_set):
        """开始进入队列并等待队列与邮箱
        Args:
            faa_path (string): 
            query_name (string): 在kass中的query name
            gene_set (string): kass中的gene set; genes(噬菌体/病毒) ; prokaryotes(细菌) ; eukaryotes(真菌)
        """
        self.faa_path = faa_path
        self.query_name = query_name
        self.gene_set = gene_set
        self.uuid = uuid()
        print(self.uuid)
        self.inqueue()
        self.wait_queue()
        self.mail_account, self.mail_passwd = self.wait_mail()
        set_mail_state(self.mail_account,'busy')
        self.dequeue()

    def inqueue(self):
        """queue文件尾添加此任务的uuid
        """
        os.system(f"echo {self.uuid} >> {QUEUE_FILE_PATH}")

    def wait_queue(self):
        """等待此任务uuid为queue第一个uuid
        """
        while True:
            with open(QUEUE_FILE_PATH, 'r') as queue_file:
                first_queue_uuid = queue_file.readline().strip()
                if first_queue_uuid == str(self.uuid):
                    return
                else:
                    print("wait_queue")
                    sleep(13)

    def wait_mail(self):
        """等待空闲邮箱
        Returns:
            tuple: (mail_account, mail_passwd)
        """
        while True:
            free_mail_list = glob_file_name("*_free")
            if len(free_mail_list) == 0:
                print("wait free mail")
                sleep(17)
            else:
                choosed_mail_account = free_mail_list[0].split("_")[0]
                mail_passwd_path = f"{MAIL_POOL_PATH}/{choosed_mail_account}_passwd"
                with open(mail_passwd_path, 'r') as mail_passwd_file:
                    mail_account = choosed_mail_account
                    mail_passwd = mail_passwd_file.readline().strip()
                    return mail_account, mail_passwd
        
    def dequeue(self):
        """出队，移除queue中第一个uuid
        """
        print("dequeue")
        with open(QUEUE_FILE_PATH,'r') as queue_file:
            assert queue_file.readline().strip() == str(self.uuid)
        os.system(f"sed -i '1d' {QUEUE_FILE_PATH}")
        
    def submit(self):
        """在kass中提交此任务
        """
        driver = webdriver.PhantomJS(PHANTOMJS_PATH)
        driver.get(KASS_URL)
        sleep(24) # 24，随意取的一个等待响应的时间，上下文的sleep也是
        driver.find_element(By.XPATH, '//*[@id="main"]/form/p[9]/input').send_keys(self.faa_path)
        ## jobs name
        driver.find_element(By.XPATH, '//*[@id="main"]/form/p[11]/input').clear()
        driver.find_element(By.XPATH, '//*[@id="main"]/form/p[11]/input').send_keys(self.query_name)
        ## email
        driver.find_element(By.XPATH, '//*[@id="main"]/form/p[13]/input').send_keys(self.mail_account)
        ## GENES
        type_set = {
            "genes": driver.find_element(By.XPATH, '//*[@id="main"]/form/p[16]/input[1]'),
            "eukaryotes": driver.find_element(By.XPATH, '//*[@id="main"]/form/p[16]/input[2]'),
            "prokaryotes": driver.find_element(By.XPATH, '//*[@id="main"]/form/p[16]/input[3]')
        }
        genes_set = type_set[self.gene_set]
        ActionChains(driver).click(genes_set).perform()
        ## submit
        submit = driver.find_element(By.XPATH, '//*[@id="main"]/form/div[2]/input[1]')   
        ActionChains(driver).click(submit).perform()   ## 提交按钮
        sleep(24)
        driver.quit()
        
    def confirm_submit(self):
        """模拟访问邮箱中的确认链接
        """
        sleep(71)
        round_counter = 0
        while True:
            round_counter += 1
            state, submit_url = get_latest_mail(self.mail_account, self.mail_passwd)
            if round_counter > 5:
                ## 5次不能得到Confirm邮件可能是垃圾邮件干扰，重新投递
                self.submit()
                sleep(24)
                round_counter = 0
            if state == "Confirm":
                confirm_submit(submit_url)
                return
            else:
                sleep(24)
               
    def wait_kass(self):
        """
        Returns:
            string: 邮箱中的结果链接
        """
        for i in range(200):
            if i == 49:
                #50*251秒不能完成则退出程序
                print("waiting too long for kass finish", file=sys.stderr)
                set_mail_state(self.mail_account,f"errorIn{self.query_name}")
                exit(1)
            # 间隔太短会引起邮箱的pop流量超额停用
            # TODO: 处理流量超额停用的情况
            sleep(251)
            print(f"wait round {i}:{i*251}s")
            state, result_url = get_latest_mail(self.mail_account, self.mail_passwd)
            if state == "Fail":
                print("set",self.mail_account,"free")
                set_mail_state(self.mail_account,"free")
                print("get Fail mail in wait_kass(self)", file=sys.stderr)
                exit(1)
            if state == "Finish":
                print("set",self.mail_account,"free")
                set_mail_state(self.mail_account, "free")
                return result_url



def glob_file_name(glob_str):
    """抓取MAIL_POOL_PATH下的glob_str
    Args:
        glob_str (string)
    Returns:
        list: 文件名列表(不包含路径)
    """
    return [file_path.split('/')[-1] for file_path in glob(f"{MAIL_POOL_PATH}/{glob_str}")]

def glob_file_path(glob_str):
    """ 抓取MAIL_POOL_PATH下的glob_str
    Args:
        glob_str (string)
    Returns:
        list: 绝对路径列表
    """
    return glob(f"{MAIL_POOL_PATH}/{glob_str}")

def set_mail_state(mail_account, state):
    """设定邮箱状态
    Args:
        mail_account (string): 邮箱地址
        state (string): free|busy
    """
    current_mail_state_file = glob_file_path(f"{mail_account}_state*")[0]
    new_mail_state_file = f"{MAIL_POOL_PATH}/{mail_account}_state_{state}"
    print(current_mail_state_file,new_mail_state_file)
    os.rename(current_mail_state_file, new_mail_state_file)

def get_latest_mail(mail_account, mail_passwd):
    """
    Args:
        mail_account (string): 
        mail_passwd (string): 
    Returns:
        tuple: (state, url) kass发送邮件的主题与目标链接
    """
    mail_server = zmail.server(mail_account, mail_passwd)
    mail = mail_server.get_latest()
    if mail['subject'] == 'KAAS - Job request accepted':
        url = re.split('[\r\n]', mail['content_text'][0])[5]
        state = 'Confirm'
    elif mail['subject'] == 'KAAS - Accepted':
        state = 'Wait'
        url = re.split('[\r\n]', mail['content_text'][0])[8]
    elif mail['subject'] == 'KAAS - Annotation was completed':
        state = 'Finish'
        url = re.split('[\r\n]', mail['content_text'][0])[8]
    else:
        print(f"get_latest_mail error:\n unknown mail subject:{mail['subject']}", file=sys.stderr)
        state = 'Fail'
        url = 'no_url'
    return state, url

def confirm_submit(submit_url):
    """访问邮件中的确认链接
    Args:
        submit_url (str): _description_
    """    
    driver = webdriver.PhantomJS(PHANTOMJS_PATH)   ## 静默运行
    driver.get(submit_url) 
    sleep(10)
    submit = driver.find_element(By.XPATH, '//*[@id="main"]/p[1]/a')
    ActionChains(driver).click(submit).perform()
    sleep(10)
    driver.quit()

def kass_download(sample_name, result_url):
    """模拟访问一次，调用kass脚本
    Args:
        result_url (string):
    """
    kass_id = result_url.split("&")[-2]
    kass_key = result_url.split("&")[-1]
    kegg_url = f"https://www.genome.jp/kaas-bin/kaas_main?mode=result&{kass_id}&{kass_key}"
    driver = webdriver.PhantomJS(PHANTOMJS_PATH)   ## 静默运行
    print("模拟访问")
    driver.get(kegg_url)
    # 像是需要浏览器模拟访问一次后才可下载ko
    sleep(20)
    driver.quit()
    kass_result_url = f"https://www.genome.jp/kaas-bin/kaas_main?mode=map&{kass_id}&{kass_key}"
    with open("url_address",'w') as url_file:
        url_file.write(kass_result_url + "\n")
    os.system(f"""echo "perl /PERSONALBIO/Work/Genome/G08/Script/kaas_download.pl  '{kass_result_url}' y" | qsub -N {sample_name}-kaas  -d `pwd` -l nodes=1:ppn=1 -q Batch3""")


def test():
    faa_path = "/PERSONALBIO/Work/Mg/Mg06/Chendl/3_BacCompleteGenome/2207/Mg202206012/MgPL202207725/colon/D18_16_4/annotation/plasmid2/4_FunctionElements/1_gene/plasmid2.protein.faa"
    query_name = faa_path.split("/")[-1].split(".")[0]
    gene_set = "prokaryotes"
    main_kass_task = KassTask(faa_path, query_name, gene_set)
    main_kass_task.submit()
    main_kass_task.confirm_submit()
    result_url = main_kass_task.wait_kass()
    kass_download(result_url)

def test_syn():
    test_kass_task = KassTask("","","")
    sleep(24)
    set_mail_state(test_kass_task.mail_account,'free')


def main():
    parser = argparse.ArgumentParser(prog=__file__, usage='%(prog)s [-h] sample_name faa_path gene_set\ngene_set:\tgenes(噬菌体/病毒) ; prokaryotes(细菌) ; eukaryotes(真菌)')
    parser.add_argument("sample_name")
    parser.add_argument("faa_path")
    parser.add_argument("gene_set", help="genes(噬菌体/病毒) ; prokaryotes(细菌) ; eukaryotes(真菌)")
    args = parser.parse_args()
    sample_name = args.sample_name
    faa_path = args.faa_path
    gene_set = args.gene_set
    faa_file_name_prefix = faa_path.split('/')[-1].split('.')[0]
    if sample_name == faa_file_name_prefix:
        query_name = f"{sample_name}-{gene_set}"
    else:
        query_name = f"{sample_name}-{faa_file_name_prefix}-{gene_set}"

    if gene_set not in ['genes', 'prokaryotes', 'eukaryotes']:
        print(f"{gene_set} not in ['genes', 'prokaryotes', 'eukaryotes']", file=sys.stderr)
        exit(1)

    main_kass_task = KassTask(faa_path, query_name, gene_set)
    main_kass_task.submit()
    main_kass_task.confirm_submit()
    result_url = main_kass_task.wait_kass()
    kass_download(sample_name, result_url)

if __name__ == "__main__":
    main()
