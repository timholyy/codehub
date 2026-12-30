import sqlite3
import os


class managerDB(object):
    def __init__(self,dbPath='./sqlite3.db'):
        self.db=dbPath
        self.connect=sqlite3.connect(self.db)
        self.cursor=self.connect.cursor()
        if os.path.getsize(self.db) == 0:
            self.connect=sqlite3.connect(self.db)
            self.cursor=self.connect.cursor()
            self.initDB()
    
    def initDB(self):
        self.execute(
'''
CREATE TABLE ANALYSIS_TASK(
TASKNAME CHAR(30) PRIMARY KEY NOT NULL,
RUNTYPE CHAR(10),
STATUS CHAR(30) NOT NULL,
START CHAR(20) ,
END CHAR(20) ,
HASH CHAR(32)
);
'''     ,()
        )
    def execute(self,sql,param):
        self.cursor.execute(sql,param)
        self.connect.commit()

    def addRecord(self,TASKNAME,RUNTYPE,STATUS="waiting",HASH=''):
        if self.isNewRecord(TASKNAME):
            insertdata=(
                TASKNAME,
                RUNTYPE,
                STATUS,
                HASH
                        )
            self.execute('INSERT INTO ANALYSIS_TASK (TASKNAME ,RUNTYPE ,STATUS,HASH) VALUES (?, ?, ?,?)',insertdata)
            return(True)

    def changeStatue(self,task,stat):
        self.execute('UPDATE ANALYSIS_TASK set STATUS = ? where TASKNAME=?',(stat,task))

    def addStartTime(self,task,time):
        self.execute('UPDATE ANALYSIS_TASK set START = ? where TASKNAME=?',(time,task))

    def addEndTime(self,task,time):
        self.execute('UPDATE ANALYSIS_TASK set END = ? where TASKNAME=?',(time,task))
        
    def isNewRecord(self,taskID):
        self.execute('SELECT * FROM ANALYSIS_TASK WHERE TASKNAME=?',(taskID,))
        return(self.cursor.fetchall() == [])

    def showAllTask(self,show=True):
        self.cursor.execute('SELECT * FROM ANALYSIS_TASK ')
        raws=self.cursor.fetchall()
        if show :
            print(raws)
        return(raws)

    def getStatus(self,task):
        self.cursor.execute('SELECT STATUS FROM ANALYSIS_TASK WHERE TASKNAME=?',(task,))
        status=self.cursor.fetchall()[0]
        status= status[0] if status else None
        return(status)
        
    def getHash(self,task):
        self.cursor.execute('SELECT HASH FROM ANALYSIS_TASK WHERE TASKNAME=?',(task,))
        status=self.cursor.fetchall()[0]
        status= status[0] if status else None
        return(status)

    def closedb(self):
        try :
            self.cursor.close()
        except:
            pass
        try :
            self.connect.close()
        except:
            pass
 
