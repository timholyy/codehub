#!/usr/bin/python
import sys
ot=open("%s"%sys.argv[2],'w')
for line in open(sys.argv[1]):
	line="\t".join(list(line))
	ot.write(line)



