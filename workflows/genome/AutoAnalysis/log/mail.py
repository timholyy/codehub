import smtplib
from email.mime.text import MIMEText
from email.header import Header



mailList={
    'support':'genome_support@personalbio.cn',
    '沈立':'shenl@personalbio.cn',
    '崔天一':'cuity@personalbio.cn',
    '陈全明':'chenqm@personalbio.cn',
    '张扬扬':'zhangyy@personalbio.cn',
    '姜晶晶':'jingjing.jiang@personalbio.cn',
    '陈宇阳':'yuyang.chen@personalbio.cn',
    '闫增强':'zengqiang.yan@personalbio.cn',
    '王童':'wangt@personalbio.cn',
    '陈迪龙':'chendl@personalbio.cn'
}


mailBodyRun=\
r'''
您好！
{contractID}/{projectID} {jobType} 已提交运行！

集群任务ID：{jobID}
工作目录：{wd}

'''
mailBodyFinished=\
r'''您好！
{contractID}/{projectID} {jobType} 已运行完成，请确认任务是否异常！

工作目录：{wd}

结果将自动拷贝到193结题目录下
'''
mailBodyFailed=\
r'''您好！
{contractID}/{projectID} {jobType} 运行失败，请检查各任务内容！

工作目录：{wd}

summary：
{summary}

{notes}

'''

mailBodyCompleted=\
r'''您好！
        项目编号：{contractID}
        开题单号：{projectID}
        项目类型：{jobType}
        客户姓名：{customer}
        销售姓名：{salesman}
        分析负责人：{bioInfo}
结果数据193路径  {reportDataDir}
结题报告193路径  {reportDir}
结题报告oss路径  {ossDir}
'''

def sendEmail(mail,password,tomail,header,mail_body,smtpAddress="smtp.qiye.163.com",smtpPort=465):
    smtp_obj=smtplib.SMTP_SSL(smtpAddress,smtpPort)
    smtp_obj.login(mail,password)
    msg=MIMEText(mail_body,'plain','utf-8')                       # 文件内容 文本格式 编码格式
    msg["Accept-Language"]="zh-CN"                               # 设置发送语言格式
    msg["Accept-Charset"]="ISO-8859-1,utf-8"                     # 设置格式 防止乱码
    msg['From']=Header(mail,'utf-8')                # 发送方信息 编码格式
    msg['To']=Header(tomail)                               # 收件方信息 编码格式
    msg['Subject']=Header(header,'utf-8')               # 标题 编码格式
    smtp_obj.sendmail(mail,tomail,msg.as_string())




def sendRunningMail(tomail,contractID,projectID,jobType,jobID,wd):
    mailBody=mailBodyRun.format(contractID=contractID,projectID=projectID,jobType=jobType,jobID=jobID,wd=wd)
    header=f'{jobType}项目 {contractID}-{projectID} 任务运行通知'
    sendEmail('shenl@personalbio.cn','Person888',tomail,header,mailBody)

def sendFinishedMail(tomail,contractID,projectID,jobType,wd):
    mailBody=mailBodyFinished.format(contractID=contractID,projectID=projectID,jobType=jobType,wd=wd)
    header=f'{jobType}项目 {contractID}-{projectID} 任务完成通知'
    sendEmail('shenl@personalbio.cn','Person888',tomail,header,mailBody)

def sendFailedMail(tomail,contractID,projectID,jobType,wd,summary="",notes=''):
    mailBody=mailBodyFailed.format(contractID=contractID,projectID=projectID,jobType=jobType,wd=wd,summary=summary,notes=notes)
    header=f'{jobType}项目 {contractID}-{projectID} 任务运行失败通知'
    sendEmail('shenl@personalbio.cn','Person888',tomail,header,mailBody)

def sendCompletedMail(tomail,contractID,projectID,jobType,customer,salesman,bioInfo,reportDir,reportDataDir,ossDir):
    mailBody=mailBodyCompleted.format(contractID=contractID,projectID=projectID,jobType=jobType,customer=customer,salesman=salesman,bioInfo=bioInfo,reportDir=reportDir,reportDataDir=reportDataDir,ossDir=ossDir)
    header=f'{jobType}项目 {contractID}-{projectID} 项目结题通知'
    sendEmail('shenl@personalbio.cn','Person888',tomail,header,mailBody)
