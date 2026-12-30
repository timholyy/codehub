from optparse import OptionParser
import os, sys, re, operator, collections, time, logging, threading

VERSION = "v1.0.0"

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
#BLAT= os.path.join(BASE_DIR, "blat.31x1")
BLAT= "blat"

PSL_COLNAMES={
    "match"    : 0,
    "mismatch"   : 1,
#   "repMatch"   : 2,
#        "N"          : 3,
#   "qGapCount"  : 4,
#   "qGapBases"  : 5,
#   "tGapCount"  : 6,
#   "tGapBases"  : 7,
    "strand"     : 8,
    "qName"      : 9,
    "qSize"      : 10,
#   "qStart"     : 11,
#   "qEnd"       : 12,
    "tName"      : 13,
    "tSize"      : 14,
#   "tStart"     : 15,
#   "tEnd"       : 16,
#   "blockCount" : 17,
    "blockSizes" : 18,
    "qStarts"    : 19,
    "tStarts"    : 20
}


def detectAS(fasta, psl, outdir, model="human") :
    beginTime = time.time()

    fastaparser = FastaParser(fasta)
    timeStamp = time.time()
    logger.info("load fasta done: %s s" %(timeStamp - beginTime ))

    pslparser = PSLParser(psl)
    print("read psl done: %s s" %(time.time() - timeStamp ))
    #sys.exit()
    timeStamp = time.time()
    pslparser.write(os.path.join(outdir, "blat", "filter.psl"))
    logger.info("filter psl done: %s s" %(time.time() - timeStamp ))
    timeStamp = time.time()

    asEvent = {"ES": 0,"IR": 0, "Alt5":0, "Alt3":0 }
    fh = open(os.path.join(outdir, "blat", "filter.psl"), 'r')
    outFH = open(outdir+'/asEvent.txt', 'w')
    outFH.write('\t'.join(["event_id", "event_type", "retained_isoform_id", "retained_start", "retained_end", "spliced_isoform_id", "site_before_spliced", "site_after_spliced"])+'\n')
    i = 0
    for line in fh:
        record = PSLRecord(line)
        i += 1

        asGap = (record.lBlocks[0][1]+1, record.lBlocks[1][0]-1)
        asGapStart5Dimer = fastaparser.fastaRecord[record.lName].seq[asGap[0]-2: asGap[0]]
        asGapStart3Dimer = fastaparser.fastaRecord[record.lName].seq[asGap[0]: asGap[0]+2]
        asGapEnd5Dimer = fastaparser.fastaRecord[record.lName].seq[asGap[1]-1: asGap[1]+1]
        asGapEnd3Dimer = fastaparser.fastaRecord[record.lName].seq[asGap[1]+1: asGap[1]+3]

        if model=="human":
            """test1"""
            if (asGap[1] - asGap[0] + 1) > 40 :
                if (asGapStart3Dimer != "GT" and asGapStart3Dimer != "GC") or (asGapEnd5Dimer != "AG") :
                    eventType= "ES"
                elif asGapStart5Dimer[1] == "G" :
                    eventType= "IR"
                else:
                    eventType= "ES"
            elif (asGap[1] - asGap[0] + 1) <= 40:
                if asGapStart3Dimer != "GT" and asGapStart3Dimer != "GC":
                    eventType= "Alt5"
                #elif asGapEnd5Dimer != "AG":
                else:
                    eventType= "Alt3" 

            """completeArticle
            if (asGapStart3Dimer == "GT" or asGapStart3Dimer == "GC") and (asGapEnd5Dimer == "AG") :
                eventType= "IR"
            elif (asGapStart3Dimer == "GT" or asGapStart3Dimer == "GC") and asGapEnd5Dimer != "AG":
                eventType= "Alt3"
            elif (asGapStart3Dimer != "GT" and asGapStart3Dimer != "GC") and asGapEnd5Dimer == "AG":
                eventType= "Alt5"
            else:
                eventType= "ES"  
            """
        elif model == "thaliana":
            """for thaliana"""
            if (asGap[1] - asGap[0] + 1) < 20:
                if asGapStart3Dimer != "GT" and asGapStart3Dimer != "GC":
                    eventType= "Alt5"
                else:
                    eventType= "Alt3"
            elif (asGap[1] - asGap[0] + 1) >= 20 and (asGap[1] - asGap[0] + 1) < 40:
                if asGapStart5Dimer[1] == "G" :
                    if asGapStart3Dimer != "GT" and asGapStart3Dimer != "GC":
                        eventType= "Alt5"
                    else:
                        eventType= "Alt3"
                else:
                    eventType= "ES"
            elif (asGap[1] - asGap[0] + 1) >= 40:
                if (asGapStart3Dimer != "GT" and asGapStart3Dimer != "GC") or (asGapEnd5Dimer != "AG") :
                    eventType= "ES"
                elif asGapStart5Dimer[1] == "G" :
                    eventType= "IR"
                else:
                    eventType= "ES"

        asEvent[eventType] += 1
        outFH.write('\t'.join([str(i), eventType, record.lName, str(asGap[0]), str(asGap[1]), record.sName, str(record.sBlocks[0][1]), str(record.sBlocks[1][0]) ])+'\n')

    outFH.close()

    outFH = open(outdir+'/asEvent.stat.txt', 'w')
    for e in asEvent:
        outFH.write("%s : %d" %(e, asEvent[e])+'\n')
    outFH.close()

    logger.info("total time: %d s" %( time.time()- beginTime ))

def runBlat(database, query, outfile):
    cmd = "%s %s %s %s -noHead" %(BLAT, database, query, outfile)
    os.system(cmd)
    logger.info("%s down." %(cmd))

def allVsAllAlign(fasta, outdir, n=10):
    beginTime = time.time()

    fastaparser = FastaParser(fasta)
    logger.info("load fasta done.")
    fastaparser.sortRecord(by="sequence length")
    if not os.path.exists(os.path.join(outdir, "blat", "splitFa")) : os.makedirs(os.path.join(outdir, "blat", "splitFa"))
    splitFaFiles = fastaparser.splitRecord(outdir= os.path.join(outdir, "blat", "splitFa"), n = n, prefix='splitFa')
    logger.info("split fasta for blat done.")
    if not os.path.exists(os.path.join(outdir, "blat", "splitPsl")) : os.makedirs(os.path.join(outdir, "blat", "splitPsl"))
    splitPslFiles = []
    threads = []
    for i in range(1, n+1):
        splitPslFiles.append(os.path.join(outdir, "blat", "splitPsl", 'splitPsl_'+str(i)+'.psl'))
        t = threading.Thread(target=runBlat, args=(splitFaFiles[i-1], fasta, splitPslFiles[i-1]))
        threads.append(t)
        t.start()

    #block father process until all thread down
    for t in threads:
        t.join()

    #merge all psl file
    os.system("cat %s > %s" %(' '.join(splitPslFiles), os.path.join(outdir, "blat", 'out.psl')))
    logger.info("All blat threads down. Total time %s s" %(time.time() - beginTime)) 
    return os.path.join(outdir, "blat", 'out.psl')

#----------------------------------------------------------------------------

class FastaRecord :
    "a fasta record."
    def __init__(self, id, seq, head =''):
        "Create a record with the given head and sequence."
        self.id       = id
        self.head     = head if head else id
        self.seq      = seq

    def __eq__(self, other) :
        return self.id == other.id and self.seq == other.seq

    def __str__(self) :
        return '>' + self.head + '\n' + self.seq + '\n'

class FastaParser(object) :
    """Parses a Fasta file to produce a sequence iterator."""
    def __init__(self, path) :
        if type(path) == type('') :
            self.instream = open(path, 'r')
        else :
            self.instream = path

        self.fastaRecord = collections.OrderedDict()
        self.loadFromFile()

    def loadFromFile(self) :
        """parse a sequence from a fasta file. """
        h = self.instream.readline().strip()
        if h[0] != '>':
            raise Exception("First line in FASTA file must start with '>' (found %s)" % h)
        h       = h[1:]
        #hList   = h.split(" ")
        seqID   = h.split(" ")[0] #hList[0]
        seq     = []

        lineNo     = 0
        for line in self.instream :
            lineNo += 1
            line     = line.strip()

            if len(line) < 1 :
                raise Exception('Blank line in FASTA file (line %d)' % lineNo)

            if line[0] == '>':
                record = FastaRecord(seqID, ''.join(seq), h)
                self.fastaRecord[seqID] = record
                h   = line[1:]
                seqID   = h.split(" ")[0]
                seq = []
                continue
            seq.append(line)

        record = FastaRecord(seqID, ''.join(seq), h)
        self.fastaRecord[seqID] = record

    def sortRecord(self, by="id") :
        """sort fasta records by id/sequence length."""
        if by == "sequence length":
            items = sorted(self.fastaRecord.items(), key=lambda obj: len(obj[1].seq), reverse=True)
            self.fastaRecord = collections.OrderedDict()
            for item in items:
                self.fastaRecord[item[0]] = item[1]

    def splitRecord(self, outdir=".", n = 10, prefix='splitSeq') :
        """split fasta record and write into different files."""
        i = 1
        files = []
        for seqID in self.fastaRecord:
            if i <= n :
                files.append(os.path.join(outdir, prefix+'_'+str(i)+'.fasta'))
                fh = open(os.path.join(outdir, prefix+'_'+str(i)+'.fasta'), 'w')  
            else :
                fh = open(os.path.join(outdir, prefix+'_'+str( i%n if i%n !=0 else n)+'.fasta'), 'a')
            fh.write(str(self.fastaRecord[seqID]))
            fh.close()
            i += 1
        return files

class PSLRecord(object) :
    """Encapsulates a single record in a PSL file."""
    def __init__(self, line, **args) :
        self.line     = line
        cols          = self.line.strip().split('\t')
        self.match    = int(cols[PSL_COLNAMES["match"]])
        self.mismatch = int(cols[PSL_COLNAMES["mismatch"]])
        self.lBlocks  = []
        self.sBlocks  = []

        # if query's size > target's size, give query 'l' prefix, 
        # if query's size = target's size and query's name > target's name, give query 'l' prefix
        # else give query 's' prefix
        if cols[PSL_COLNAMES["qSize"]] >  cols[PSL_COLNAMES["tSize"]] or \
         ( cols[PSL_COLNAMES["qSize"]] == cols[PSL_COLNAMES["tSize"]] and \
           operator.gt(cols[PSL_COLNAMES["qName"]], cols[PSL_COLNAMES["tName"]] )) :
            l       = "q"
            s       = "t"
            self.lq = True
        else :
            l       = "t"
            s       = "q"
            self.lq = False

        self.lName =     cols[PSL_COLNAMES[l+"Name"]] #long sequence name
        self.lSize = int(cols[PSL_COLNAMES[l+"Size"]])
        self.sName =     cols[PSL_COLNAMES[s+"Name"]] #short sequence name
        self.sSize = int(cols[PSL_COLNAMES[s+"Size"]])

        blockSizes = [ int(a) for a in cols[PSL_COLNAMES["blockSizes"]].split(',') if a ]
        lStarts    = [ int(a) for a in cols[PSL_COLNAMES[l+"Starts"]].split(',') if a ]
        sStarts    = [ int(a) for a in cols[PSL_COLNAMES[s+"Starts"]].split(',') if a ]

        for i in range(0, len(blockSizes)) :
            self.lBlocks.append((lStarts[i], lStarts[i] + blockSizes[i] - 1))
            self.sBlocks.append((sStarts[i], sStarts[i] + blockSizes[i] - 1))

        #for k in PSL_COLNAMES.keys() :
        #    setattr(self, k, cols[PSL_COLNAMES[k]])
        #self.parseBlock(cols[PSL_COLNAMES["blockSizes"]], cols[PSL_COLNAMES["qStarts"]], cols[PSL_COLNAMES["tStarts"]])

    def __cmp__(self, other):
        """sort psl record by match, mismatch, gaps"""
        if (self.lName, self.sName) != (other.lName, other.sName) or (self.lName, self.sName) != (other.lName, other.sName) : 
            raise Exception(str(self) + " and " + str(other) + "don't share same query and target! They can't be compared!\n")

        if self.match < other.match :
            return -1
        elif self.match > other.match :
            return 1
        elif self.mismatch > other.mismatch :
            return -1
        elif self.mismatch < other.mismatch :
            return 1
        elif sum([b[1]-b[0]+1 for b in self.lBlocks]) < sum([b[1]-b[0]+1 for b in other.lBlocks]) :
            return -1
        elif sum([b[1]-b[0]+1 for b in self.lBlocks]) > sum([b[1]-b[0]+1 for b in other.lBlocks]) :
            return 1
        elif len(self.lBlocks) > len(other.lBlocks) :
            return -1
        elif len(self.lBlocks) < len(other.lBlocks) :
            return 1

    def __gt__(self, other):
        """compare psl record by match, mismatch, gaps"""
        if (self.lName, self.sName) != (other.lName, other.sName) or (self.lName, self.sName) != (other.lName, other.sName) :
            raise Exception(str(self) + " and " + str(other) + "don't share same query and target! They can't be compared!\n")

        if self.match < other.match :
            return False
        elif self.match > other.match :
            return True
        elif self.mismatch > other.mismatch :
            return False
        elif self.mismatch < other.mismatch :
            return True
        elif sum([b[1]-b[0]+1 for b in self.lBlocks]) < sum([b[1]-b[0]+1 for b in other.lBlocks]) :
            return False
        elif sum([b[1]-b[0]+1 for b in self.lBlocks]) > sum([b[1]-b[0]+1 for b in other.lBlocks]) :
            return True
        elif len(self.lBlocks) > len(other.lBlocks) :
            return False
        elif len(self.lBlocks) < len(other.lBlocks) :
            return True

    def __str__(self) :
        return "PSL Record: %s %s (match: %d)" % (self.lName, self.sName, self.match )

    def blockNum(self, minLen=0):
        """stat number of block with length > specified length"""
        return len([ b for b in self.lBlocks if b[1]-b[0]+1 > minLen])

    def blockSizes(self, minLen=0):
        """return list of length of blocks with length > specified length"""
        return [b[1]-b[0]+1 for b in self.lBlocks if b[1]-b[0]+1 > minLen]

    def blockTotalSize(self, minLen=0):
        """return total length of blocks with length > specified length"""
        return sum([b[1]-b[0]+1 for b in self.lBlocks if b[1]-b[0]+1 > minLen])

    def parseBlock(self, blockSizes, qStarts, tStarts) :
        blockSizes   = [ a for a in blockSizes.split(',') if a ]
        qStarts      = [ a for a in qStarts.split(',') if a ]
        tStarts      = [ a for a in tStarts.split(',') if a ]
        self.qBlocks = []
        self.tBlocks = []
        for i in range(0, len(blockSizes)) :
            self.qBlocks.append((qStarts[i], qStarts[i] + blockSizes[i] - 1))
            self.tBlocks.append((tStarts[i], tStarts[i] + blockSizes[i] - 1))

class PSLParser(object) :
    """Parses a psl file to produce a PSLRecord iterator."""
    def __init__(self, path, **args) :
        if type(path) == type('') :
            self.instream = open(path, 'r')
        else :
            self.instream = path

        self.pslRecord ={}
        self.loadFromFile()

    def __iter__(self) :
        return self

    def loadFromFile(self) :
        lineNo = 0
        for line in self.instream :
            lineNo += 1
            logger.info("reading psl line %d." %(lineNo)) 
            if not re.match(r'\d', line): continue # skip head

            line = line.strip()
            c    = line.split('\t')
        
            if c[PSL_COLNAMES["qName"]] == c[PSL_COLNAMES["tName"]] : continue # skip if query and target are the same sequence
            if c[PSL_COLNAMES["strand"]] == "-" : continue # skip if query and target are on reverse strand

            rec = PSLRecord(line)
            if rec.lSize < 1000 or rec.sSize < 1000: continue
            if rec.blockNum() != 2: continue 

            blockTotalSize = rec.blockTotalSize()
            if rec.match/blockTotalSize < 0.99 : continue #identity >= 99%
            if blockTotalSize != rec.sSize: continue #coverage =100%

            asGap = (rec.lBlocks[0][1]+1, rec.lBlocks[1][0]-1)
            if asGap[1] - asGap[0] + 1 <=5 : continue #AS Gap > 100bp #completeArticle use this 
            if rec.lBlocks[0][1] - rec.lBlocks[0][0] + 1 < 100 : continue # distance from 5' >= 100bp
            if rec.lBlocks[1][1] - rec.lBlocks[1][0] + 1 < 100 : continue # distance from 3' >= 100bp

            # if query and target have more than one alignment, then save the best one
            if rec.lName+'\t'+rec.sName not in self.pslRecord or \
               (rec.lName+'\t'+rec.sName in self.pslRecord and rec > self.pslRecord[rec.lName+'\t'+rec.sName]):
                self.pslRecord[rec.lName+'\t'+rec.sName] = rec

        self.recordIter = iter(self.pslRecord.values())

    def next(self) :
        """Iterator implementation."""
        try :
            rec = next(self.recordIter)
            return rec
        except StopIteration:
            return None

    def write(self, file):
        """Iterator implementation."""
        fh = open(file, 'w')
        for rec in self.pslRecord.values():
            fh.write(rec.line+'\n')
        fh.close()

############################################################
if __name__ == '__main__': 
    # Establish command-line options:
    parser = OptionParser(usage="""%prog [options]""")
    parser.add_option('-f', dest='fasta',     help='isoform fasta')
    parser.add_option('-p', dest='psl',     help='blat psl result')
    parser.add_option('-t', dest='thread',  default=10,  type="int", help='blat running thread, default %default')
    #parser.add_option('-m', dest='model',  default="human",  help='model for classify AS event type, now only "human" and "thaliana"')
    parser.add_option('-o', dest='outdir',  default=".", help='outdir')
    opts, args = parser.parse_args(sys.argv[1:])

    #if not opts.psl or not os.path.exists(opts.psl): raise Exception("psl file is not given!")
    if not opts.fasta or not os.path.exists(opts.fasta) : raise Exception("fasta file is not given!")

    if not os.path.exists(opts.outdir): os.makedirs(opts.outdir)
    logger = logging.getLogger("DenovoSplice")
    logger.setLevel(logging.DEBUG)
    formatter = logging.Formatter("[%(asctime)s] [%(levelname)s] %(message)s")

    #logFile
    fh = logging.FileHandler(os.path.join(opts.outdir, 'run.log'), mode='w', encoding='utf-8')
    fh.setFormatter(formatter)
    fh.setLevel(logging.INFO)
    logger.addHandler(fh)

    #console
    ch = logging.StreamHandler()
    ch.setFormatter(formatter)
    ch.setLevel(logging.WARNING)
    logger.addHandler(ch)

    blatResult = allVsAllAlign(opts.fasta, opts.outdir, n=opts.thread)
    detectAS(opts.fasta, blatResult, opts.outdir) #, opts.model
    #detectAS(opts.fasta, opts.psl, opts.outdir) #, opts.model

