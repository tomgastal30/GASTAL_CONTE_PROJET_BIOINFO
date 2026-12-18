#!/usr/bin/python3
#-*- coding : utf-8 -*-


__authors__ = ("Tom", "Ryan")
__contact__ = ("tom.gastal@etu.umontpellier.fr","ryan.conte@etu.umontpellier.fr")
__version__ = "0.0.1"
__licence__ = """This program is free software: you can redistribute it and/or modify 
        it under the terms of the GNU General Public License as published by 
        the Free Software Foundation, either version 3 of the License, or
        (at your option) any later version.
        This program is distributed in the hope that it will be useful,
        but WITHOUT ANY WARRANTY; without even the implied warranty of
        MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
        GNU General Public License for more details.
        You should have received a copy of the GNU General Public License
        along with this program. If not, see <https://www.gnu.org/licenses/>.
        Remi is beautiful, I love him."""


     
    ### OPTION LIST:
        ##-h or --help : help information
        ##-i or --input: input file (.sam)
        ##-o or --output: output name files (.txt)

    #Synopsis:
        ##SamReader.py -h or --help # launch the help.
        ##SamReader.py -i or --input <file> # Launch SamReader to analyze a samtools file (.sam) and print the result in the terminal
        ##SamReader.py -i or --input <file> -o or --output <name> # Launch SamReader to analyze a samtools file (.sam) and print the result in the file called <name>
  


############### IMPORT MODULES ###############

import os, sys, re, matplotlib.pyplot as plt, io

# Stockage des resultats en memoire
historique = io.StringIO()

# Conservation du terminal original
terminal = sys.stdout

class Tee:
    def write(self, message):
        terminal.write(message)
        historique.write(message)

    def flush(self):
        terminal.flush()
        historique.flush()

# Affichage dans le terminal et stockage en memoire
sys.stdout = Tee()

### Open the given file ONCE as a list of parsed read dictionaries ###
def openSam(file_path):
    reads = []
    has_reads = False
    with open(file_path, "r") as sam_file:
        for ligne in sam_file:
            if not ligne or ligne.startswith("@"):  # don't work with the header lines
                continue
            colonnes = ligne.strip().split("\t") # convert the columns in lists
            has_reads = True
            if len(colonnes) < 11: # Check SAM format (at least 11 columns)
                raise ValueError("Invalid SAM file: less than 11 columns.")

            if isMapped(int(colonnes[1])): # ignore unmapped reads
                reads.append({
                    "qname": colonnes[0],
                    "flag": int(colonnes[1]),
                    "qualite": int(colonnes[4]),
                    "cigar": str(colonnes[5]),
                    "size": int(colonnes[8])
                    #, "raw_columns": colonnes # Keep the full row in case other functions need other columns
            })
    if not has_reads:
        raise ValueError("Empty SAM file or no mapped reads found.")

    return reads

# 2/ Functions to analyse the different columns in the file

#### Analyse the flag and what it corresponds to ####
def flagAnalyse(flag) :
    
    Dico_flag = {0:"has multiple segments", 1:"is properly aligned", 2:"is unmapped",
    3:"with the next segment unmapped", 4:"is reverse complemented", 5:"with next segment reverse complemented",
    6:"forward strand", 7:"reverse strand", 8:"secondary alignment", 9:"QC failed",
    10:"PCR or optical duplicate", 11:"supplementary alignment"} # functionnal decomposition of the flag
    n = 11 # highest 2^n possible value
    while flag-2**n < 0 and n >= 0 :
        n += -1
  
    if flag-2**n >= 0 and n >= 0 :
        return(str(Dico_flag[n]) + (", " + flagAnalyse(flag-2**n) if flag-2**n > 0 else "")) # recursive call

#### Flag is mapped or not ####
def isMapped(flag):
    return not (flag & 4) # return TRUE if the flag correspond to unmapped reads
# ==> uses the binary decomposition &, which search if the 4 bit is activated or not in the flag

### Analyse the CIGAR = regular expression that summarise each read alignment ###
def readCigar(cigar): 
    ext = re.findall(r'\w',cigar) # split cigar 
    key=[] 
    value=[]    
    val=""
    for i in range(0,len(ext)): # For each numeric values or alpha numeric
        if (ext[i] == 'M' or ext[i] == 'I' or ext[i] == 'D' or ext[i] == 'S' or ext[i] == 'H' or ext[i] == "N" or ext[i] == 'P'or ext[i] == 'X'or ext[i] == '=') :
            key.append(ext[i])
            value.append(val)
            val = ""
        else :
            val = "" + val + ext[i]  # Else concatenate in order of arrival
    dico = {}
    n = 0
    for k in key:   # Dictionnary contruction in range size lists              
        if k not in dico.keys():    # for each key, insert int value
            dico[k] = int(value[n])   # if key not exist, create and add value
            n += 1
        else:
            dico[k] += int(value[n])  # if key exist add value
            n += 1
        
    totalValue = 0 # Total number of mutations
    for v in dico :
        totalValue += dico[v]

    mutList = ['M','I','D','S','H','N','P','X','=']
    res = ""
    for mut in mutList : # Calculated percent of mutation if mut present in the dictionnary, else, percent of mut = 0
        if mut in dico.keys() :
            res += (str(round((dico[mut] * 100) / totalValue, 2)) + ";")
        else :
            res += ("0.00" + ";")
    return [res, int(round((dico['M'] * 100) / totalValue, 2))]


### Count the number of reads of each flag lower than a given quality limit + functional analysis of the flag ###
def readsCount(reads, n):
    compteur = {}
    for read in reads:

        qname = read["qname"]   
        flag = read["flag"]
        qualite = read["qualite"]
        
        if qualite <= n: # quality comparison
                if flag in compteur:
                    compteur[flag]["count"] += 1 # indent the entry
                    compteur[flag]["qnames"].append(qname) # add the qname to the list
                else :   
                    compteur[flag] = {"count": 1, "qnames": [qname]} # create the entry
    total = 0
    for flag, infos in compteur.items() :
        print("Flag :", flag,", number of reads :", infos["count"])
        print("Informations : the read is", flagAnalyse(flag))
        total += infos["count"]

        # Search for complementary flags
        for other_flag, other_infos in compteur.items():
            if flag < other_flag:
                common_qnames = set(infos["qnames"]) & set(other_infos["qnames"])

                if common_qnames:
                    print("<### COMPLEMENTARY FLAGS ###>")

    print("TOTAL = ", str(total))

### Count the number of reads for each mutation percentage interval ###
def alignmentCount(reads):
    compteur = {}
    for read in reads:
            
        cigar = read["cigar"]
        if cigar in compteur :
            compteur[cigar] += 1
        else :
            compteur[cigar] = 1
    
    cigar_compteur = {(0,50) : 0, (51,90) : 0, (91,99) : 0, (100,100) : 0} # mutation percentage intervals
    total = 0

    for keys,values in compteur.items():
        for intervalle in cigar_compteur:
            cigar = readCigar(keys)[1] # extract the cigar + convert it into mutation percentage
            debut, fin = intervalle
            if debut <= cigar <= fin:
                cigar_compteur[(debut,fin)] += values
                total += int(values)
    
    print(str((0,50)) + "% = Non homogeneous alignments, number of reads : " + str(cigar_compteur[(0,50)]))
    print(str((51,90)) + "% = Moderately homogeneous alignments, number of reads : " + str(cigar_compteur[(51,90)]))
    print(str((91,99)) + "% = Almost perfectly homogeneous alignments, number of reads : " + str(cigar_compteur[(91,99)]))
    print(str(100) + "% = Perfectly homogeneous alignments, number of reads : " + str(cigar_compteur[(100,100)]))
    print("TOTAL = ", str(total))

### Count the number of reads for each quality interval, lower than a given quality limit ###
def qualite(reads, n): 
    compteur = {}
    if n < 11 : # only create one entry if n<11
        compteur[0,n] = 0
    else :
        compteur[0,10] = 0
        for i in range(11,n,10) : # 11 to n by 10s
            if n < i+11 :
                compteur[i,n] = 0
            else :
                compteur[i,i+9]=0
    for read in reads:

        qualite = read["qualite"]
        for intervalle in compteur :
            debut, fin = intervalle
            if debut <= qualite <= fin : # compare the quality in the intervals
                compteur[intervalle] += 1
                break
    total = 0
    x=[]
    y=[]
    for keys,values in compteur.items():
        print("Qualite : " + str(keys) + ", number of reads : " + str(values))
        x.append(str(keys))
        y.append(values)
        total += int(values)
    print("TOTAL = ", str(total))
    return x,y

def graphique_qualite(x, y):
    plt.bar(x,y,color="steelblue", edgecolor="black")
    plt.xlabel("quality maping")
    plt.ylabel("Nomber of reads")
    plt.title("Distribution of quality by nomber of reads")
    plt.show(block=False)

def plotIndels(indel_count):
    if not indel_count:
        print("Aucun alignement à afficher.")
        return
    # Axe X : pourcentages d'Indels par pas de 0,1 %
    x = [i / 10 for i in range(round(max(indel_count) * 10) + 1)]
    # Axe Y : nombre de reads pour chaque pourcentage
    y = [indel_count[p] for p in x]

    plt.figure(figsize=(12, 6))
    plt.plot(x, y, color="steelblue", linewidth=1.5)
    plt.xlabel("Pourcentage d'Indels (%)")
    plt.ylabel("Nombre de reads")
    plt.title("Distribution du pourcentage d'Indels par read")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.show(block=False)
    plt.pause(0.1)

#### Summarize the results ####

## Output function ?

#### Main function ####

def main(argv):

    if len(argv) < 1: # if no argument is given, the code don't run
        print("Usage: python script.py <mapping_file>")
        print("The User must specify the mapping file in argument.")
        sys.exit(1)
    
    path = argv[0] # mapping file = first argument
    while True:
        if not(os.path.isfile(path) and os.path.exists(path) and path.endswith(".sam")): # test if the path is an existing sam file
            print(path + " does not exists or isn't a sam file.")
            path = input("Give an existing sam file/path (must have the .sam extension): ")
            continue
    
        try:
            reads = openSam(path)
            break

        except ValueError as e:
            print(e)
            path = input("Give a valid SAM file: ")

    rep = input("Do you want to use a quality limit ? [y/n] : ")
    while rep != 'y' and rep!= 'n':
        rep = input("Please answer by 'y' or 'n' : ")
    if rep == 'y':
        n = int(input("Enter a quality limit for the quality intervals (between 0 and 60). By default, we recommand 30 : "))
        while n<0 or n>60 :
            n = int(input("Please, re-enter a quality limit for the quality intervals (between 0 and 60). By default, we recommand 30 : "))
    else:
        n = 60 # maximum value for the quality limit = no limit

    print('\n')
    print("##### QUALITY LIMIT = " + str(n) + " #####")
    print('\n')
    print("## READS LIST = LIST OF DICTIONARIES ##")
    print("One read correspond to one dictionary in the list. An example is given below with the first read in the list.")
    print("FIRST READ = " + str(reads[1]))
    print('\n')
    print("############ NUMBER OF READS IN EACH FLAG + INTERPRETATION (Q1 / Q2) ############" + '\n')
    readsCount(reads, n)
    print('\n')
    print("############ NUMBER OF READS PER CIGAR (Q3) ############" + '\n')
    indel_count = alignmentCount(reads)
    print('\n')
    
        grap2 = input("Do you want to see the plot about the distribution of quality by nomber of reads ? [y/n] : ")
    while grap2 != 'y' and grap2 !='n':
        grap2= input("Please answer by 'y' or 'n' : ")
    if grap2 == 'y':
        plotIndels(indel_count)

    print("############ NUMBER OF READS PER QUALITY INTERVAL (Q4) ############" + '\n')
    x,y = qualite(reads, n)
    print('\n')
    
    grap = input("Do you want to see the plot about the distribution of quality by nomber of reads ? [y/n] : ")
    while grap != 'y' and grap !='n':
        grap= input("Please answer by 'y' or 'n' : ")
    if grap == 'y':
        graphique_qualite(x,y)
        


    
############### LAUNCH THE SCRIPT ###############
 
if __name__ == "__main__":
    main(sys.argv[1:])

# Restauration du terminal
sys.stdout = terminal

# Proposition d'exportation

choix_export = input("Would you want to export your result (The graphs are not included; you must download them separately)? [y/n] : ")
while choix_export !='y' and choix_export != 'n' :
    choix_export = input("Please answer by 'y' or 'n' : ")
if choix_export in ["y"]:
    nom = input("Name your fichier of resultant : ")
    if not nom:
        nom = "resultats"
    if not nom.endswith(".txt"):
        nom += ".txt"
    with open(nom, "w", encoding="utf-8") as fichier:
        fichier.write(historique.getvalue())
else:
    print("Aucun fichier exporté.")

historique.close()