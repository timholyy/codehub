from scipy.stats import binom
import sys,optparse

optParser=optparse.OptionParser(
	usage="%prog [option] -cfg config -out outdir "
)
optParser.add_option("-i","--in",type="string",dest="infile",help="input filename,shold be CX outfile")
optParser.add_option("-o","--out",type="string",dest="outfile",help="output file")
optParser.add_option("-c","--convertion",type="float",dest="convertion",help="bsseq convertion rate")
if len( sys.argv ) == 1 :
	optParser.print_help()
	sys.exit(1)
(options, args) = optParser.parse_args() 
#psn_config=config_read(options.config)
#print(psn_config.keys())

o=open(options.outfile,"w")

with open(options.infile,"r") as f:
	for line in f:
		lines=[]
		lines=line.strip().split("\t")
		try:
			ml=float(lines[3])*100/(float(lines[3])+float(lines[4]))
		except ZeroDivisionError:
			ml=0
		pvalue=binom.pmf(k=float(lines[3]),p=1-options.convertion,n=(float(lines[3])+float(lines[4])))
		lines.insert(5,pvalue)
		lines.insert(3,ml)
		o.writelines("\t".join([str(i) for i in lines])+"\n")
