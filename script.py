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

#### Convert the flag into binary ####
def flagBinary(flag) :

    flagB = bin(int(flag)) # Transform the integer into a binary.
    flagB = flagB[2:] # Remove '0b' Example: '0b1001101' > '1001101'
    flagB = list(flagB) 
    if len(flagB) < 12: # Size adjustement to 12 (maximal flag size)
        add = 12 - len(flagB) # We compute the difference between the maximal flag size (12) and the length of the binary flag.
        for t in range(add):
            flagB.insert(0,'0') # We insert 0 to complete until the maximal flag size.
    return flagB

#### Analyse the flag and what it corresponds to ####
def flagAnalyse(flag) :
    
    Dico_flag = {0:"Multiple segments", 1:"Segment properly aligned", 2:"Segment unmapped",
    3:"Next segment unmapped", 4:"SEQ reverse complemented", 5:"SEQ next segment reverse complemented",
    6:"Forward read", 7:"Reverse read", 8:"Secondary alignment", 9:"Not passing filters",
    10:"PCR or optical duplicate", 11:"Supplementary alignment"}
    n = 11 # highest 2^n possible value
    while flag-2**n < 0 and n >= 0:
        n += -1
  
    if flag-2**n >= 0 and n >= 0:
        return(str(Dico_flag[n]) + " / " + str(flagAnalyse(flag-2**n)))
    else:
        return("")
            


#### Analyze the unmapped reads (not paired) ####
def unmapped(sam_line):
    
    unmapped_count = 0
    with open ("only_unmapped.fasta", "a+") as unmapped_fasta, open("summary_unmapped.txt", "w") as summary_file:
        for line in sam_line:
            col_line = line.split("\t")
            flag = flagBinary(col_line[1])

            if int(flag[-3]) == 1:
                unmapped_count += 1
                unmapped_fasta.write(toStringOutput(line))

        summary_file.write("Total unmapped reads: " + str(unmapped_count) + "\n") 
        return unmapped_count

#### Analyze the partially mapped reads ####
def partiallyMapped(sam_line):
    
    partially_mapped_count = 0

    with open ("only_partially_mapped.fasta", "a+") as partillay_mapped_fasta, open("summary_partially_mapped.txt", "w") as summary_file:
        for line in sam_line:
            col_line = line.split("\t")
            flag = flagBinary(col_line[1]) # We compute the same 

            if int(flag[-2]) == 1: 
                if col_line[5] != "100M":
                    partially_mapped_count += 1
                    partillay_mapped_fasta.write(toStringOutput(line))

        summary_file.write("Total partially mapped reads: " + str(partially_mapped_count) + "\n") 
        return partially_mapped_count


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
            dico[k] += int(value[n])  # inf key exist add value
            n += 1
    return dico

### Analyse the CIGAR = regular expression that summarise each read alignment ###
def percentMutation(dico):
        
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
    return res

def globalPercentCigar():
    """
      Global representation of cigar distribution.
    """
    
    with open ("outpuTable_cigar.txt","r") as outpuTable, open("Final_Cigar_table.txt", "w") as FinalCigar:
        nbReads, M, I, D, S, H, N, P, X, Egal = [0 for n in range(10)]

        for line in outpuTable :
            mutValues = line.split(";")
            nbReads += 2
            M += float(mutValues[2])+float(mutValues[12])
            I += float(mutValues[3])+float(mutValues[13])
            D += float(mutValues[4])+float(mutValues[14])
            S += float(mutValues[5])+float(mutValues[15])
            H += float(mutValues[6])+float(mutValues[16])
            N += float(mutValues[7])+float(mutValues[17])
            P += float(mutValues[8])+float(mutValues[18])
            X += float(mutValues[9])+float(mutValues[19])
            Egal += float(mutValues[10])+float(mutValues[20])

        FinalCigar.write("Global cigar mutation observed :"+"\n"
                        +"Alignlent Match : "+str(round(M/nbReads,2))+"\n"
                        +"Insertion : "+str(round(I/nbReads,2))+"\n"
                        +"Deletion : "+str(round(D/nbReads,2))+"\n"
                        +"Skipped region : "+str(round(S/nbReads,2))+"\n"
                        +"Soft Clipping : "+str(round(H/nbReads,2))+"\n"
                        +"Hard Clipping : "+str(round(N/nbReads,2))+"\n"
                        +"Padding : "+str(round(P/nbReads,2))+"\n"
                        +"Sequence Match : "+str(round(Egal/nbReads,2))+"\n"
                        +"Sequence Mismatch : "+str(round(X/nbReads,2))+"\n")

def readsCount():
    compteur = {}
    with open ("mapping.sam","r") as outpudata:
        for m, ligne in enumerate(outpudata):
            if not ligne or ligne.startswith("@"):
                continue
            colonnes = ligne.strip().split("\t")
            flag = colonnes[1]
            if flag in compteur :
                compteur[flag] += 1
            else:   
                compteur[flag] = 1
        print(compteur)
    for keys,values in compteur.items():
        print("Flag : " + str(keys) + ", number of reads : " + str(values))
        print("Informations : ", flagAnalyse(int(keys)))

def qualite(n = 60):
    compteur = {}
    if n < 11 :
        compteur[0,n] = 0
    else :
        compteur[0,10] = 0
        for i in range(11,n,10):
            if n < i+11 :
                compteur[i,n] = 0
            else :
                compteur[i,i+9]=0
    with open ("mapping.sam","r") as outpudata:
        for m, ligne in enumerate(outpudata):
            if not ligne or ligne.startswith("@"):
                continue
            colonnes = ligne.strip().split("\t")
            qualite = int(colonnes[4])
            for intervalle in compteur:
                debut, fin =intervalle
                if debut <= qualite <= fin :
                    compteur[intervalle] += 1
                    break
        print(compteur)
    for keys,values in compteur.items():
        print("Qualite : " + str(keys) + ", number of reads : " + str(values))
        

 
#### Summarise the results ####



#### Main function ####

def main(argv):
    print("############ NUMBER OF READS IN EACH FLAG + INTERPRETATION (Q1 / Q2) ############" + '\n')
    print(readsCount())
    print("############ NUMBER OF READS PER QUALITY INTERVALLE (Q4) ############" + '\n')
    print(qualite(60))






    

############### LAUNCH THE SCRIPT ###############

if __name__ == "__main__":
    main(sys.argv[1:])
