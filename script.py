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
        along with this program. If not, see <https://www.gnu.org/licenses/>."""


     
    ### OPTION LIST:
        ##-h or --help : help information
        ##-i or --input: input file (.sam)
        ##-o or --output: output name files (.txt)

    #Synopsis:
        ##SamReader.py -h or --help # launch the help.
        ##SamReader.py -i or --input <file> # Launch SamReader to analyze a samtools file (.sam) and print the result in the terminal
        ##SamReader.py -i or --input <file> -o or --output <name> # Launch SamReader to analyze a samtools file (.sam) and print the result in the file called <name>
  


############### IMPORT MODULES ###############

import os, sys, re

############### FUNCTIONS TO :

## 1/ Check, 

## 2/ Read, 

## 3/ Store,

## 4/ Analyse 

#### Analyse the flag and what it corresponds to ####
def flagAnalyse(flag) :
    
    Dico_flag = {0:"Multiple segments", 1:"Segment properly aligned", 2:"Segment unmapped",
    3:"Next segment unmapped", 4:"SEQ reverse complemented", 5:"SEQ next segment reverse complemented",
    6:"Forward read", 7:"Reverse read", 8:"Secondary alignment", 9:"Not passing filters",
    10:"PCR or optical duplicate", 11:"Supplementary alignment"} # functionnal decomposition of the flag
    n = 11 # highest 2^n possible value
    while flag-2**n < 0 and n >= 0 :
        n += -1
  
    if flag-2**n >= 0 and n >= 0 :
        return(str(Dico_flag[n]) + " / " + str(flagAnalyse(flag-2**n))) # recursive call
    else:
        return("")

### Analyse the CIGAR = regular expression that summarise each read alignment ###
def readCigar(cigar): 
   
    ext = re.findall('\w',cigar) # split cigar 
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

### Open the given file ONCE as a a list of parsed read dictionaries ###
def parse_sam(file_path):
    """Opens a .sam file once and returns a list of parsed read dictionaries."""
    reads = []
    with open(file_path, "r") as sam_file:
        for ligne in sam_file:
            if not ligne or ligne.startswith("@"):  # Skip empty or header lines
                continue
            colonnes = ligne.strip().split("\t")
            reads.append({
                "flag": int(colonnes[1]),
                "qualite": int(colonnes[4]),
                "size": int(colonnes[8]),
                "raw_columns": colonnes  # Keep the full row in case other functions need other columns
            })
    return reads

### Count the number of reads of each flag lower than a given quality limit + functional analysis of the flag ###
def readsCount(file):
    compteur = {}
    n = int(input("Enter a quality limit for the number of reads of each flag (between 0 and 60): "))
    while n<0 or n>60 : # if the quality limit isn't in the interval of the file [0:60]
        n = int(input("Please, re-enter a quality limit for the quality intervals (between 0 and 60): "))
    with open (file,"r") as outpudata : # open the mapping.sam file read-only
        for m, ligne in enumerate(outpudata) :
            if not ligne or ligne.startswith("@") : # don't work with the header lines
                continue
            colonnes = ligne.strip().split("\t") # convert the columns in lists
            flag = colonnes[1]
            qualite = int(colonnes[4])
            size = int(colonnes[8])
            if qualite <= n and size != 0: # quality comparison + ignore unmapped reads
                if flag in compteur:
                    compteur[flag] += 1 # indent the entry
                else :   
                    compteur[flag] = 1 # create the entry
    print('\n')
    print("##### QUALITY = " + str(n) + " #####" + '\n') 
    for keys,values in compteur.items() :
        print("Flag : " + str(keys) + ", number of reads : " + str(values))
        print("Informations : ", flagAnalyse(int(keys)))

### Count the number of reads for each mutation percentage interval ###
def alignmentCount(file):
    compteur = {}
    with open (file,"r") as outpudata :
        for m, ligne in enumerate(outpudata) :
            if not ligne or ligne.startswith("@") : 
                continue
            colonnes = ligne.strip().split("\t")
            cigar = colonnes[5]
            size = int(colonnes[8])
            if size != 0: # ignore unmapped reads
                if cigar in compteur :
                    compteur[cigar] += 1
                else :
                    compteur[cigar] = 1
    cigar_compteur = {(0,50) : 0, (51,90) : 0, (91,99) : 0, (100,100) : 0} # mutation percentage intervals

    for keys,values in compteur.items():
        for intervalle in cigar_compteur:
            cigar = readCigar(keys)[1] # extract the cigar + convert it into mutation percentage
            debut, fin = intervalle
            if debut <= cigar <= fin:
                cigar_compteur[(debut,fin)] += values
    
    print(str((0,50)) + "% = Non homogeneous alignments, number of reads : " + str(cigar_compteur[(0,50)]))
    print(str((51,90)) + "% = Moderately homogeneous alignments, number of reads : " + str(cigar_compteur[(51,90)]))
    print(str((91,99)) + "% = Almost perfectly homogeneous alignments, number of reads : " + str(cigar_compteur[(91,99)]))
    print(str(100) + "% = Perfectly homogeneous alignments, number of reads : " + str(cigar_compteur[(100,100)]))

### Count the number of reads for each quality interval, lower than a given quality limit ###
def qualite(file):
    n = int(input("Enter a quality limit for the quality intervals (between 0 and 60): "))
    while n<0 or n>60 :
        n = int(input("Please, re-enter a quality limit for the quality intervals (between 0 and 60): "))
    print('\n')
    print("##### QUALITY = " + str(n) + " #####" + '\n') 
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
    with open (file,"r") as outpudata:
        for m, ligne in enumerate(outpudata):
            if not ligne or ligne.startswith("@") :
                continue
            colonnes = ligne.strip().split("\t")
            qualite = int(colonnes[4])
            for intervalle in compteur :
                debut, fin = intervalle
                if debut <= qualite <= fin : # compare the quality in the intervals
                    compteur[intervalle] += 1
                    break
    for keys,values in compteur.items():
        print("Qualite : " + str(keys) + ", number of reads : " + str(values))
        

 
#### Summarise the results ####



#### Main function ####

def main(argv):

    if len(argv) < 1: # if no argument is given, the code don't run
        print("Usage: python script.py <mapping_file>")
        print("The User must specify the mapping file in argument.")
        sys.exit(1)

    mapping_file = argv[0] # mapping file = first argument

    print('\n')
    print("############ NUMBER OF READS IN EACH FLAG + INTERPRETATION (Q1 / Q2) ############" + '\n')
    readsCount(mapping_file)
    print('\n')
    print("############ NUMBER OF READS PER CIGAR (Q3) ############" + '\n')
    alignmentCount(mapping_file)
    print('\n')
    print("############ NUMBER OF READS PER QUALITY INTERVAL (Q4) ############" + '\n')
    qualite(mapping_file)
    print('\n')





    

############### LAUNCH THE SCRIPT ###############

if __name__ == "__main__":
    main(sys.argv[1:])
