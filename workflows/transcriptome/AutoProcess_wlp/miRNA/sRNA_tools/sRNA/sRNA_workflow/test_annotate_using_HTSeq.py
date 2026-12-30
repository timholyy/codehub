import HTSeq
import sys, getopt

opts, args = getopt.getopt(sys.argv[1:], "d:a:o:")
for opt, value in opts:
    if opt == "-d":
        database = value
    elif opt == "-o":
        output_file = value
    elif opt == "-a":
        arf_file = value

f_db = open(database, "r")
db = HTSeq.GenomicArrayOfSets("auto", stranded = True)
for line in f_db.readlines():
    line = line.strip('\n')
    fields = line.split("\t")
    if(fields[3] <> '.'):
        iv = HTSeq.GenomicInterval(fields[0], int(fields[1]) - 1, int(fields[2]), fields[3])
        db[iv] += fields[4]
    else:
        iv = HTSeq.GenomicInterval(fields[0], int(fields[1]) - 1, int(fields[2]), '+')
        db[iv] += fields[4]
        iv = HTSeq.GenomicInterval(fields[0], int(fields[1]) - 1, int(fields[2]), '-')
        db[iv] += fields[4]
f_db.close()

f_o = open(output_file, 'w')
f_arf = open(arf_file, 'r')
for line in f_arf.readlines():
    line = line.strip('\n')
    fields = line.split('\t')
    iv = HTSeq.GenomicInterval(fields[5], int(fields[7]) - 1, int(fields[8]), fields[10])
    temp = list(db[iv].steps())
    target = temp[0][1]
    if(len(temp) > 1):
        for i in range(1, len(temp)):
            target = target & temp[i][1]
    if(len(target) > 0):
        for i in target:
            f_o.write('%s\t%s\t%s\t%s\t%s\t%s\n' % (fields[0], 
                                                 fields[5], 
                                                 int(fields[7]), 
                                                 int(fields[8]), 
                                                 fields[10], 
                                                 i))
f_arf.close()
f_o.close()
