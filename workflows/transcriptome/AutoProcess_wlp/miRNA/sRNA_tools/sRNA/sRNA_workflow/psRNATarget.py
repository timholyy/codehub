#!/usr/bin/python
import urllib
import urllib2
import re
import time
from sRNA_tools import Time
import sys
import getopt

def psRNATarget(miR_path, cDNA_path, output):
    miR = open(miR_path, 'r').read()
    cDNA = open(cDNA_path,'r').read()
    url = 'http://plantgrn.noble.org/psRNATarget/output.do'
    values = {"dosubmit":"yes",
                "function":"3",
                "miRNA_file":"",
                "miRNA_seqcon":miR,
                "cDNA_file":"",
                "cDNA_seqcon":cDNA,
                "expect":'3.0',
                "hspsize":'20',
                "top":'200',
                "upe":'25.0',
                "targetup":'17',
                "targetdown":'13',
                "cutpos1":'9',
                "cutpos2":'11',
                "Submit":'Submit'
                }
    data = urllib.urlencode(values)
    req = urllib2.Request(url, data)
    time.sleep(120)
    flzx = True
    while flzx:
        try:
            response = urllib2.urlopen(req)
            html = response.read()
            response.close()
            flzx = False
        except:
            print "post data failed! try again 300s later! " + Time()
            time.sleep(300)
    print html
    f = open('html', 'w')
    f.write(html)
    f.close()
    sessionid = re.findall(r'http://plantgrn.noble.org/psRNATarget/output.do\?sessionid=([0-9]*)', html)[0]
    result_url = 'http://plantgrn.noble.org/psRNATarget/output.do?sessionid=%s&page=1&contentype=text&inckeyword=&expect=3.0&upe=25.0&sort1=srna_realacc&sort2=hsp_expect' % sessionid
    flzx = True
    while flzx:
        try:
            result = urllib2.urlopen(result_url).read()
            if re.findall(r'Please import the downloaded file into Excel 2007 or above version', result):
                flzx = False
        except:
            print "result unavailable! try again 180s later! " + Time()
            time.sleep(180)
    f = open(output, 'w')
    f.write(result)
    f.close()

def main():
    opts, args = getopt.getopt(sys.argv[1:], "m:c:o:")
    for opt, value in opts:
        if opt == "-m":
            miR_path = value
        elif opt == "-c":
            cDNA_path = value
        elif opt == "-o":
            output = value
    psRNATarget(miR_path, cDNA_path, output)

if __name__ == '__main__':
    main()
