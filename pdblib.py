#!/usr/bin/python

"""@author: Hugues RIPOCHE"""

import os
import sys
import urllib2
import fetch_file_or_url
import re # for rest_describe_pdb

def three_to_one(prot, sep=None):
      """ translate a protein sequence from 3 to 1 letter code
      sep - separator if not one of the whitespace characters
      """
      code = {"GLY" : "G", "ALA" : "A", "LEU" : "L", "ILE" : "I",
              "ARG" : "R", "LYS" : "K", "MET" : "M", "CYS" : "C",
              "TYR" : "Y", "THR" : "T", "PRO" : "P", "SER" : "S",
              "TRP" : "W", "ASP" : "D", "GLU" : "E", "ASN" : "N",
              "GLN" : "Q", "PHE" : "F", "HIS" : "H", "VAL" : "V",
              # Two additional amino acids are in some species coded for by codons that are usually interpreted as stop codons
              "SEC" : "U", # selenocysteine
              "PYL" : "O", # pyrrolysine
              # Ambiguous
              "ASX" : "B", # asparagine or aspartic acid
              "GLX" : "Z", # glutamine or glutamic acid
              "XLE" : "J", # leucine or isoleucine
              # modified amino acids
              "MSE" : "M", # selenomethionine
              "HYP" : "P", # hydroxyproline
              "MLY" : "K", # modified lysine
              "SEP" : "S", # phosphoryled serine
              "PTR" : "Y", # phosphoryled thyrosine
              "TPO" : "T"} # phosphoryled threonine
      newprot = ""
      for aa in prot.split(sep):
            newprot += code.get(aa, "X")
      return(newprot)

def protein_len(st):
    return(len(st) - st.count("X"))

def fasta_to_hashtable(textfile):
    """read fasta file into (in memory) hashtable"""
    hashtable = {}
    handler = open(textfile,"r")
    text = handler.read()
    fasta_items = text.split(">")
    for fasta_item in fasta_items:
        fasta = fasta_item.split("\n")
        header = fasta[0].strip()
        body = "".join(fasta[1:]).strip()
        hashtable[header] = body
    handler.close()
    hashtable.pop("", None)
    return hashtable

def hashtable_to_fasta(hashtable, filename):
    """write (in memory) hashtable to file"""
    handler = open(filename,"w")
    for key in hashtable.keys():
        handler.write(">%s" % key)
        s = ""
        for index, character in enumerate(hashtable[key]):
            if index % 60 == 0:
                s += "\n"
            s += character
        handler.write(s+"\n")
    handler.close()

def hashtable_to_fasta_string(hashtable):
    """write (in memory) hashtable to a string"""
    result = ""
    for key in hashtable.keys():
        s = ">%s" % key
        for index, character in enumerate(hashtable[key]):
            if index % 60 == 0:
                s += "\n"
            s += character
        result += s + "\n"
    return(result)

def execute(cmd):
    """execute system command"""
    print(cmd)
    os.system(cmd)

def mafft (input_fasta, output_fasta):
    """run mafft with default options"""
    cmd = "/usr/bin/mafft --auto --inputorder " + input_fasta + " > " + output_fasta
    execute(cmd)

def similarity(key1, val1, key2, val2):
    """compute similarity from two sequences 'val1' and 'val2' named 'key1' and 'key2'"""
    input_file = key1 + "_" + key2 + ".fasta"
    output_file = input_file + ".out"
    dict_in = {}
    dict_in[key1] = val1
    dict_in[key2] = val2
    m = max(len(val1), len(val2))
    #print("dict_in", dict_in)
    hashtable_to_fasta(dict_in, input_file)
    mafft(input_file, output_file)
    dict_out = fasta_to_hashtable(output_file)
    if len(dict_out.keys()) != 2:
        print("Error: this dictionary file should contain exactly two sequences: " + dict_out)
        sys.exit(1)
    #print("dict_out", dict_out)
    vals = []
    for key in dict_out.keys():
        vals.append(dict_out[key])
        #print(key, "len", len(dict_out[key]))
        #print(key, "-", dict_out[key].count("-"))
    if len(vals[0]) != len(vals[1]):
        print("Error: aligned sequences should have same length: %s, %s" % (key1, key2))
    nb_matches = 0
    for i in range(len(vals[0])):
        if vals[0][i].isalpha() and vals[1][i].isalpha():
            nb_matches += 1
    #print("nb_matches", nb_matches)
    #print("m", m)
    os.remove(input_file)
    os.remove(output_file)
    return(float(nb_matches) / float(m))

def sim(key1, val1, key2, val2):
    if val1 == val2:
        return 1.0
    else:
        return 0.0

class Pdb(object):
    """Defines Protein Data Bank objects"""

    def __init__(self):
        self.filename = ""
        self.code = ""
        self.header = []
        self.title = []
        self.seqres = ""
        self._chains = {}
        self.chains = {}
        self.atom = {}
        self.content = None

    def __init__(self, filename):
        """parse Pdb file or url and catches exceptions"""
        self.filename = filename
        self.code = ""
        self.header = []
        self.title = []
        self.seqres = ""
        self._chains = {}
        self.chains = {}
        self.atom = {}
        self.content = fetch_file_or_url.fetch_file_or_url(filename)
        self.parse()

    def parse(self):
        if not self.content == None:
            try:
                for line in self.content.split("\n"):
                    if line[:6] == "HEADER":
                        self.header.append(line[10:50].strip())
                        self.code = line[62:66]
                    if line[:5] == "TITLE":
                        self.title.append(line[10:80].strip())
                    if line[:6] == "SEQRES":
                        self.seqres += line + "\n"
                    if line[:6] == "SEQRES":
                        key = line[11:12].strip()
                        value = three_to_one(line[19:70])
                        if not key in self._chains.keys():
                            self._chains[key] = ""
                        self._chains[key] += value
                    if line[:6] == "SEQRES":
                        key = self.code + "_" + line[11:12].strip()
                        value = three_to_one(line[19:70])
                        if not key in self.chains.keys():
                            self.chains[key] = ""
                        self.chains[key] += value
                    if line[:4] == "ATOM":
                        key = line[21:22]
                        if not key in self.atom.keys():
                            self.atom[key] = []
                        self.atom[key].append(line)
            except IOError, e:
                print(e)

    def header_to_html(self):
        """translate field 'header' into html string"""
        if self.header == []:
            return ""
        else:
            result = ""
            for item in self.header:
                result += item.lower() + "<br />"
            return result

    def title_to_html(self):
        """translate field 'title' into html string"""
        if self.title == []:
            return ""
        else:
            result = ""
            for item in self.title:
                result += item.lower() + "<br />"
            return result

    def get_length(self):
        s = ""
        if self.chains != None:
            for key in self.chains.keys():
                s += "%s\t%i\n" % (key, len(self.chains[key]))
        return(s)

    def get_long_chains_ids(self):
        hashtable = self._chains
        result = []
        for key in hashtable.keys():
            if protein_len(hashtable[key]) > 20:
                result.append(key)
        return(sorted(result))

    def __str__(self):
        """returns string for self"""
        return "filename=" + self.filename + "\n" \
+ "CODE=" + self.code.__str__() + "\n" \
+ "HEADER=" + self.header.__str__() + "\n" \
+ "TITLE=" + self.title.__str__() + "\n" \
+ "SEQRES=" + self.seqres.__str__() + "\n" \
+ "CHAINS=" + self.chains.__str__() + "\n" \
+ "ATOM=" + self.atom.keys().__str__() + "\n"

def filter_by_similarity(directory, extension, filename):
    files = os.listdir(directory)
    with open(filename, "w") as handler:
       handler.write(directory + "\n") 
       for f1 in files:
            if f1.endswith(extension):
                p1 = Pdb(directory + f1)
                if p1.chains != None:
                    for chain1 in p1.chains.keys():
                        for f2 in files:
                            if f2.endswith(extension):
                                p2 = Pdb(directory + f2)
                                if p2.chains != None:
                                    for chain2 in p2.chains.keys():
                                        if chain1 != chain2:
                                            #s = similarity(chain1, p1.chains[chain1], chain2, p2.chains[chain2])
                                            s = sim(chain1, p1.chains[chain1], chain2, p2.chains[chain2])
                                            if s == 1.0:
                                                handler.write("%s\t%s\t%f\n" % (chain1, chain2, s))

def filter_by_length(directory, extension, filename):
    files = os.listdir(directory)
    with open(filename, "w") as handler:
        handler.write(directory + "\n") 
        for f in files:
            if f.endswith(extension):
                pdb = Pdb(directory + f)
                handler.write(pdb.get_length())
                pdb = None

def pdb_filter_by_length(directory, extension, filename):
    files = os.listdir(directory)
    with open(filename, "w") as handler:
        handler.write(directory + "\n") 
        for f in files:
            if f.endswith(extension):
                pdb = Pdb(directory + f)
                print(pdb.code)
                l = map(len,pdb.chains.values())
                if len(l)>0:
                    handler.write("%s,%i\n" % (pdb.code,max(l)))
                else:
                    handler.write("%s,0\n" % pdb.code)
                pdb = None

def pdb_to_fasta(directory, extension, output_fasta):
    files = os.listdir(directory)
    with open(output_fasta, "a") as handler:
        handler.write(directory + "\n") 
        for f in files:
            if f.endswith(extension):
                pdb = Pdb(directory + f)
                chains = pdb.chains
                if chains != None:
                    handler.write(hashtable_to_fasta_string(chains))
                pdb = None

def index_pdb(directory, extension):
    """index PDB codes according to SEQRES lines"""
    files = os.listdir(directory)
    hashtable = {}
    for f in files:
        if f.endswith(extension):
            pdb = Pdb(directory + f)
            code = pdb.code
            seqres = pdb.seqres
            print(code)
            if not seqres in hashtable.keys():
                hashtable[seqres] = [code]
            else:
                hashtable[seqres].append(code)
    return(hashtable)

def list_identical_pdb(directory, extension, output):
    """output lists of identical PDB according to SEQRES lines"""
    h = index_pdb(directory, extension)
    with open(output, "w") as handler:
        for key, value in h.items():
            handler.write(sorted(value).__str__() + "\n")

# cf. http://pythex.org/
# cf. http://www.tutorialspoint.com/python/python_reg_expressions.htm
def rest_describe_pdb(code):
    result = ""
    title = ""
    keywords = ""
    content = fetch_file_or_url.fetch_file_or_url("http://www.rcsb.org/pdb/rest/describePDB?structureId=%s" % code.lower())
    #print(content)
    pattern_title = re.compile(r'title="([^"]*)"')
    title_search = pattern_title.search(content)
    if title_search != None:
        title = title_search.group(1)
    pattern_keywords = re.compile(r'keywords="([^"]*)"')
    keywords_search = pattern_keywords.search(content)
    if keywords_search != None:
        keywords = keywords_search.group(1)
    return((keywords, title))

def get_title_by_code(code):
    try:
        entry = "http://www.lcqb.upmc.fr/jet2_viewer/data/chain/" + code.upper()[:4] + ".pdb"
    except ValueError, e:
        #print(e)
        entry = ""
    pdb = Pdb(entry)
    if pdb == None or pdb.content == None:
        header = ""
        title = ""
    else:
        header = pdb.header_to_html()
        title = pdb.title_to_html()
    return(title)

def test1():
    """runs tests"""

    prot ="""GLN ALA GLN ILE THR GLY ARG PRO GLU TRP ILE TRP LEU
 ALA LEU GLY THR ALA LEU MET GLY LEU GLY THR LEU TYR
 PHE LEU VAL LYS GLY MET GLY VAL SER ASP PRO ASP ALA
 LYS LYS PHE TYR ALA ILE THR THR LEU VAL PRO ALA ILE
 HIS CYS SER ASN"""

    print("three_to_one", three_to_one(prot) == "QAQITGRPEWIWLALGTALMGLGTLYFLVKGMGVSDPDAKKFYAITTLVPAIHCSN")

    pdb0 = Pdb("/home/ripoche/jet2_viewer/data_sets/huang/1ALL.pdb")
    print(pdb0)
    print("header", pdb0.header == ['LIGHT-HARVESTING PROTEIN'])
    print("title", pdb0.title == ['ALLOPHYCOCYANIN'])
    print("chains", pdb0.chains == {'1ALL_A': 'SIVTKSIVNADAEARYLSPGELDRIKSFVTSGERRVRIAETMTGARERIIKQAGDQLFGKRPDVVSPGGNAYGADMTATCLRDLDYYLRLITYGIVAGDVTPIEEIGVVGVREMYKSLGTPIEAIAEGVRAMKSVATSLLSGADAAEAGSYFDYLIGAMS', '1ALL_B': 'MQDAITSVINSSDVQGKYLDASAIQKLKAYFATGELRVRAATTISANAANIVKEAVAKSLLYSDVTRPGGXMYTTRRYAACIRDLDYYLRYATYAMLAGDPSILDERVLNGLKETYNSLGVPIGATVQAIQAMKEVTAGLVGGGAGKEMGIYFDYICSGLS'})
    print(pdb0.get_length())

    pdb1 = Pdb("/home/ripoche/jet2_viewer/data_sets/huang/1ALL.pdb.gz")
    print(pdb1)
    print("header", pdb1.header == ['LIGHT-HARVESTING PROTEIN'])
    print("title", pdb1.title == ['ALLOPHYCOCYANIN'])
    print("chains", pdb1.chains == {'1ALL_A': 'SIVTKSIVNADAEARYLSPGELDRIKSFVTSGERRVRIAETMTGARERIIKQAGDQLFGKRPDVVSPGGNAYGADMTATCLRDLDYYLRLITYGIVAGDVTPIEEIGVVGVREMYKSLGTPIEAIAEGVRAMKSVATSLLSGADAAEAGSYFDYLIGAMS', '1ALL_B': 'MQDAITSVINSSDVQGKYLDASAIQKLKAYFATGELRVRAATTISANAANIVKEAVAKSLLYSDVTRPGGXMYTTRRYAACIRDLDYYLRYATYAMLAGDPSILDERVLNGLKETYNSLGVPIGATVQAIQAMKEVTAGLVGGGAGKEMGIYFDYICSGLS'})
    print(pdb1.get_length())

    pdb2 = Pdb("/home/ripoche/jet2_viewer/data_sets/huang/1APM.pdb")
    print(pdb2)
    print("header", pdb2.header == ['TRANSFERASE(PHOSPHOTRANSFERASE)'])
    print("title", pdb2.title == ['2.0 ANGSTROM REFINED CRYSTAL STRUCTURE OF THE CATALYTIC', 'SUBUNIT OF CAMP-DEPENDENT PROTEIN KINASE COMPLEXED WITH A','PEPTIDE INHIBITOR AND DETERGENT'])
    print("chains", pdb2.chains == {'1APM_I': 'TTYADFIASGRTGRRNAIHD', '1APM_E': 'GNAAAAKKGXEQESVKEFLAKAKEDFLKKWETPSQNTAQLDQFDRIKTLGTGSFGRVMLVKHKESGNHYAMKILDKQKVVKLKQIEHTLNEKRILQAVNFPFLVKLEFSFKDNSNLYMVMEYVAGGEMFSHLRRIGRFAEPHARFYAAQIVLTFEYLHSLDLIYRDLKPENLLIDQQGYIQVTDFGFAKRVKGRTWXLCGTPEYLAPEIILSKGYNKAVDWWALGVLIYEMAAGYPPFFADQPIQIYEKIVSGKVRFPSHFSSDLKDLLRNLLQVDLTKRFGNLKNGVNDIKNHKWFATTDWIAIYQRKVEAPFIPKFKGPGDTSNFDDYEEEEIRVXINEKCGKEFTEF'})
    print(pdb2.get_length())

    pdb3 = Pdb("foo")
    print(pdb3)
    print("header", pdb3.header == [])
    print("title", pdb3.title == [])
    print("chains", pdb3.chains == {})
    print(pdb3.get_length())

    pdb4 = Pdb("http://www.rcsb.org/pdb/files/1AVX.pdb")
    print(pdb4)
    print("header", pdb4.header == ['COMPLEX (PROTEINASE/INHIBITOR)'])
    print("title", pdb4.title == ['COMPLEX PORCINE PANCREATIC TRYPSIN/SOYBEAN TRYPSIN', 'INHIBITOR, TETRAGONAL CRYSTAL FORM'])
    print("chains", pdb4.chains == {'1AVX_A': 'IVGGYTCAANSIPYQVSLNSGSHFCGGSLINSQWVVSAAHCYKSRIQVRLGEHNIDVLEGNEQFINAAKIITHPNFNGNTLDNDIMLIKLSSPATLNSRVATVSLPRSCAAAGTECLISGWGNTKSSGSSYPSLLQCLKAPVLSDSSCKSSYPGQITGNMICVGFLEGGKDSCQGDSGGPVVCNGQLQGIVSWGYGCAQKNKPGVYTKVCNYVNWIQQTIAAN', '1AVX_B': 'DFVLDNEGNPLENGGTYYILSDITAFGGIRAAPTGNERCPLTVVQSRNELDKGIGTIISSPYRIRFIAEGHPLSLKFDSFAVIMLCVGIPTEWSVVEDLPEGPAVKIGENKDAMDGWFRLERVSDDEFNNYKLVFCPQQAEDDKCGDIGISIDHDDGTRRLVVSKNKPLVVQFQKLD'})
    print(pdb4.get_length())

    pdb5 = Pdb("http://www.rcsb.org/pdb/files/1BNC.pdb")
    print(pdb5)
    print("header", pdb5.header == ['FATTY ACID BIOSYNTHESIS'])
    print("title", pdb5.title == ['THREE-DIMENSIONAL STRUCTURE OF THE BIOTIN CARBOXYLASE', 'SUBUNIT OF ACETYL-COA CARBOXYLASE'])
    print("chains", pdb5.chains == {'1BNC_A': 'MLDKIVIANRGEIALRILRACKELGIKTVAVHSSADRDLKHVLLADETVCIGPAPSVKSYLNIPAIISAAEITGAVAIHPGYGFLSENANFAEQVERSGFIFIGPKAETIRLMGDKVSAIAAMKKAGVPCVPGSDGPLGDDMDKNRAIAKRIGYPVIIKASGGGGGRGMRVVRGDAELAQSISMTRAEAKAAFSNDMVYMEKYLENPRHVEIQVLADGQGNAIYLAERDCSMQRRHQKVVEEAPAPGITPELRRYIGERCAKACVDIGYRGAGTFEFLFENGEFYFIEMNTRIQVEHPVTEMITGVDLIKEQLRIAAGQPLSIKQEEVHVRGHAVECRINAEDPNTFLPSPGKITRFHAPGGFGVRWESHIYAGYTVPPYYDSMIGKLICYGENRDVAIARMKNALQELIIDGIKTNVDLQIRIMNDENFQHGGTNIHYLEKKLGLQEK', '1BNC_B': 'MLDKIVIANRGEIALRILRACKELGIKTVAVHSSADRDLKHVLLADETVCIGPAPSVKSYLNIPAIISAAEITGAVAIHPGYGFLSENANFAEQVERSGFIFIGPKAETIRLMGDKVSAIAAMKKAGVPCVPGSDGPLGDDMDKNRAIAKRIGYPVIIKASGGGGGRGMRVVRGDAELAQSISMTRAEAKAAFSNDMVYMEKYLENPRHVEIQVLADGQGNAIYLAERDCSMQRRHQKVVEEAPAPGITPELRRYIGERCAKACVDIGYRGAGTFEFLFENGEFYFIEMNTRIQVEHPVTEMITGVDLIKEQLRIAAGQPLSIKQEEVHVRGHAVECRINAEDPNTFLPSPGKITRFHAPGGFGVRWESHIYAGYTVPPYYDSMIGKLICYGENRDVAIARMKNALQELIIDGIKTNVDLQIRIMNDENFQHGGTNIHYLEKKLGLQEK'})
    print(pdb5.get_length())

    for p in [pdb0, pdb1, pdb2, pdb4, pdb5]:
        hashtable_to_fasta(p.chains, p.code + ".fasta")

    #for p1 in [pdb0, pdb1, pdb2, pdb4, pdb5]:
    #    if p1.chains != None:
    #        for chain1 in p1.chains.keys():
    #            for p2 in [pdb0, pdb1, pdb2, pdb4, pdb5]:
    #                if p2.chains != None:
    #                    for chain2 in p2.chains.keys():
    #                        if chain1 != chain2:
    #                            s = similarity(chain1, p1.chains[chain1], chain2, p2.chains[chain2])
    #                            print("similarity:", chain1, chain2, s)

# not to be executed as cgi
#test1()

def test2():
    for code in ["1ALL", "1APM", "1AVX", "1BNC"]:
        s = similarity(code + ".fasta")
        print(s)

#test2()

def filter(directory, extension):
    #filter_by_length(directory, extension, "filter_by_length.txt")
    filter_by_similarity(directory, extension, "filter_by_sim.txt")

#filter("/home/ripoche/jet2_viewer/data_sets/huang/", ".pdb")
#filter("/LGM/common/db/pdb/data/structures/all/pdb/", ".ent.gz")

#pdb_to_fasta("/home/ripoche/jet2_viewer/data_sets/huang/", ".pdb", "huang.fasta")
#pdb_to_fasta("/LGM/common/db/pdb/data/structures/all/pdb/", ".ent.gz", "pdb.fasta")
#pdb_to_fasta("/LGM/common/db/pdb/data/biounit/coordinates/all/", ".gz", "biounit.fasta")

#list_identical_pdb("/home/ripoche/jet2_viewer/data_sets/huang/", ".pdb", "identical_huang.txt")
#list_identical_pdb("/LGM/common/db/pdb/data/structures/all/pdb/", ".ent.gz", "identical_pdb.txt")

#pdb_filter_by_length("/home/ripoche/jet2_viewer/data_sets/huang/", ".pdb", "length_huang.csv")
#pdb_filter_by_length("/LGM/common/db/pdb/data/structures/all/pdb/", ".ent.gz", "length_pdb.csv")

def test3():
    print(protein_len("AAAAAAAAXX"))
    print(protein_len("XXXXXXXXXX"))

    pdb2 = Pdb("/home/ripoche/jet2_viewer/data_sets/huang/1APM.pdb")
    print(pdb2)
    print("header", pdb2.header == ['TRANSFERASE(PHOSPHOTRANSFERASE)'])
    print("title", pdb2.title == ['2.0 ANGSTROM REFINED CRYSTAL STRUCTURE OF THE CATALYTIC', 'SUBUNIT OF CAMP-DEPENDENT PROTEIN KINASE COMPLEXED WITH A','PEPTIDE INHIBITOR AND DETERGENT'])
    print("chains", pdb2.chains == {'1APM_I': 'TTYADFIASGRTGRRNAIHD', '1APM_E': 'GNAAAAKKGXEQESVKEFLAKAKEDFLKKWETPSQNTAQLDQFDRIKTLGTGSFGRVMLVKHKESGNHYAMKILDKQKVVKLKQIEHTLNEKRILQAVNFPFLVKLEFSFKDNSNLYMVMEYVAGGEMFSHLRRIGRFAEPHARFYAAQIVLTFEYLHSLDLIYRDLKPENLLIDQQGYIQVTDFGFAKRVKGRTWXLCGTPEYLAPEIILSKGYNKAVDWWALGVLIYEMAAGYPPFFADQPIQIYEKIVSGKVRFPSHFSSDLKDLLRNLLQVDLTKRFGNLKNGVNDIKNHKWFATTDWIAIYQRKVEAPFIPKFKGPGDTSNFDDYEEEEIRVXINEKCGKEFTEF'})
    print(pdb2.get_length())
    print("long_chains_ids", pdb2.get_long_chains_ids())

    pdb = Pdb("/home/ripoche/jet2_viewer/data_sets/huang/1YTF.pdb")
    print("chains", pdb.chains)
    print(pdb.get_length())
    print("long_chains_ids", pdb.get_long_chains_ids())

#test3()

def test4():
    print(rest_describe_pdb("1WDW"))
    print(rest_describe_pdb("foo"))

#test4()

def test5():
    print(get_title_by_code("9ATC"))

#test5()
