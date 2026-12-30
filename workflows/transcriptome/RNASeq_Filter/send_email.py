import smtplib
from email.mime.text import MIMEText
from email.mime.multipart import MIMEMultipart
from email.mime.application import MIMEApplication
from email.header import Header
import json
import optparse  
import os
import glob
import sys
import time
import re
import pandas as pd

scriptDir=os.path.dirname(os.path.realpath(__file__))

if __name__ == '__main__':
    parser=optparse.OptionParser(usage='"usage:%prog [options] arg1,arg2"',version="%prog 1.2")  
    parser.add_option('-j','--json',  
                    action='store',dest='json',  
                    help='project info file, in json formate')
    parser.add_option('-e','--error_info',  
                    action='store',dest='error_info',  
                    help='error info') 
    parser.add_option('-s','--sender',  
                    action='store',default = 'hudb@personalbio.cn',dest='sender',  
                    help='sender mail')
    parser.add_option('-f','--attachment',  
                    action='store',default = 'attachment_file.txt',dest='attachment',  
                    help='attachment file')     
    parser.add_option('-o','--output',  
                    action='store',dest='output',default = './',  
                    help='report directory [default:%default]')
    
    options,args=parser.parse_args()  
    if not options.json and not options.error_info:
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)


    
    # 设置发件人和收件人
    sender = options.sender  # 发件人邮箱
    password = 'was114476'  # 发件人邮箱密码
    receivers = ['transsupport@personalbio.cn','liyun.huang@personalbio.cn','shenlk@personalbio.cn','hudb@personalbio.cn']  # 收件人邮箱列表
    #receivers = ['shenlk@personalbio.cn',"jiajun.zhang@personalbio.cn"]
    cc_addr='tonwh@personalbio.cn'
    # 设置邮件主题和内容
    f=open(options.json,"r",encoding='utf-8') 
    project_info = json.load(f)
    f.close()
    contractID=project_info["project"]["contractID"]
    projectID=project_info["project"]["projectID"]
    support_info=project_info["project"]["techSuport"]
    analysis_note=project_info["project"]["projectInfo"]

    support=pd.read_table(f"{scriptDir}/support_info.txt",header=None,sep="\t",index_col=0)
    support_mail=support.to_dict()[2]
    receivers.append(support_mail[support_info])
    

    subject = f"{contractID}/{projectID} {options.error_info}" # 主题
    content = f"""{support_info}:
            合同单号：{contractID}
            开题单号：{projectID}
            项目报错信息：{options.error_info},具体信息请看附件
            分析任务备注：{analysis_note}
            请查收，谢谢！

    """
    # 将邮件内容转换为UTF-8编码
    content = content.encode('utf-8')
    # 构造邮件内容
    # message = MIMEText(content, 'plain', 'utf-8')
    message = MIMEMultipart()
    # 添加邮件正文
    message.attach(MIMEText(content, 'plain', 'utf-8'))
    
        # 添加附件
    if os.path.exists(options.attachment):
        filename = options.attachment
        with open(filename, 'rb') as f:
            attachment = MIMEApplication(f.read())
            attachment.add_header('Content-Disposition', 'attachment', filename=filename)
            message.attach(attachment)
    
    message['From'] = Header(sender, 'utf-8')
    message['To'] = Header(','.join(receivers), 'utf-8')
    message['Cc'] = Header(cc_addr, 'utf-8') # 抄送
    message['Subject'] = Header(subject, 'utf-8') # 主题
    # 发送邮件
    try:
        smtpObj = smtplib.SMTP('smtp.personalbio.cn')  # 邮件服务器地址
        smtpObj.login(sender, password)  # 登录
        smtpObj.sendmail(sender,receivers, message.as_string())  # 发送邮件
        print("邮件发送成功")
    except Exception as e:
        print("邮件发送失败：", e)
