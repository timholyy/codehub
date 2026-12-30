import os
import sys
import optparse

ppi_db_dir="/PERSONALBIO/work/transcriptome/Datum/Database/PPI"
scriptDir=os.path.dirname(os.path.realpath(__file__))
from collections import Counter



def taxid_choose(blast_out):
    blast_info={}
    with open(blast_out,"r") as fi:
        for line in fi.readlines():
            lines=line.strip().split("\t")
            protein_id=lines[1]
            taxid=protein_id.split(".")[0]
            blast_info[lines[0]]=taxid
    most_taxid = Counter(blast_info.values()).most_common(1)[0][0]
    return most_taxid
    
            
            
            

if __name__ == '__main__':
    parser=optparse.OptionParser(usage='"usage:%prog [options] arg1,arg2,arg3"',version="%prog 1.2")  
    parser.add_option('-f','--fasta',  
                    action='store',dest='fasta',  
                    help='fasta seq,cds seq or Unigene.fa')    
    parser.add_option('-s','--species',  
                    action='store',dest='species',  
                    help='species information :plant | animal | fungi')
    parser.add_option('--dbtype',  
                    action='store',dest='dbtype',  default = 'nucl',
                    help='dbtype : nucl or protein > [default:%default]')
    parser.add_option('-o','--output',  
                    action='store',dest='output',default = './',  
                    help='outout file  [default:%default]')
 
    options,args=parser.parse_args()  
    if not options.fasta or not options.species :
        os.system("python3 "+sys.argv[0]+" -h")
        sys.exit(1)
    options.output=os.path.realpath(options.output)
    
    #1000 Fasta sequences are randomly selected
    rand_fa_command=f'perl {scriptDir}/Rand_blast_fa.pl -fa {options.fasta} -o {options.output}/Rand.fa'
    print(rand_fa_command)
    os.system(rand_fa_command)
    #species Database
    if options.species == "plant":
        database=f'{ppi_db_dir}/SpDB/Plant.sequences.v11.5.fa.dmnd'
    elif options.species == "animal":
        database=f'{ppi_db_dir}/SpDB/Animal.sequences.v11.5.fa.dmnd'
    elif options.species == "fungi":
        database=f'{ppi_db_dir}/SpDB/Fungi.sequences.v11.5.fa.dmnd'
    else:
        print("Please check your species information")
        sys.exit(1)
        
    #diamond blast
    if options.dbtype == "nucl":
        blast_command=f'diamond blastx -q {options.output}/Rand.fa  -d {database} -o {options.output}/blast.{options.species}.out  -e 0.00001 -f 6 -p 20 --more-sensitive --max-target-seqs 1'
    else :
        blast_command=f'diamond blastp -q {options.output}/Rand.fa  -d {database} -o {options.output}/blast.{options.species}.out  -e 0.00001 -f 6 -p 20 --more-sensitive --max-target-seqs 1'
    print(blast_command)
    os.system(blast_command)
    
    #Find the closest homologous species
    most_taxid=taxid_choose(f'{options.output}/blast.{options.species}.out')
    print("Find the closest homologous species taxid is "+ most_taxid)
    #diamond blast the closest homologous species
    if options.dbtype == "nucl":
            blast_taxid_command=f'diamond blastx -q {options.fasta}  -d {ppi_db_dir}/database/{most_taxid}.protein.sequences.v11.5.fa.dmnd -o {options.output}/blast.{most_taxid}.out  -e 0.00001 -f 6 -p 20 --more-sensitive --max-target-seqs 1'
    else :
        blast_taxid_command=f'diamond blastp -q {options.fasta}  -d {ppi_db_dir}/database/{most_taxid}.protein.sequences.v11.5.fa.dmnd -o {options.output}/blast.{most_taxid}.out  -e 0.00001 -f 6 -p 20 --more-sensitive --max-target-seqs 1'
    print(blast_taxid_command)
    os.system(blast_taxid_command)
    ppi_commond=f'perl {scriptDir}/blastx2PPI.pl {options.output}/blast.{most_taxid}.out  {ppi_db_dir}/database/{most_taxid}.protein.links.v11.5.txt.gz {options.output}/PPI.txt'
    print(ppi_commond)
    os.system(ppi_commond)
    
    
    
