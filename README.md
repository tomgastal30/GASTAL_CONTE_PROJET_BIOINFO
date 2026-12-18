######################
##### 15/12/2026 #####
#### GASTAL CONTE ####
##  Bioinfo Project ##
#####   HAI724I  #####
######################<br>
There are several possible options for running our script.

[-h/--help] <br>
&emsp;to see what other options are possible <br>
-i / --input <br>
&emsp;to insert a file<br>
[-o/--output] <br>
&emsp;which allows you to create a text file to save what you have done<br>

```bash
python3 script.py [-h / --help] -i Input.sam [-o/ --output 'name_you_want.txt']
```

In this project, we perform the analysis of a mapping Sam file.
To do so, we program a Python code with several functions to have information about the reads.
These functions are used to:
- Count the number of mapped reads for each flag
- Give the functionnal information about each flag
- Count the number of mapped reads based on the Cigar, which is an homogeneity indicator
- Count the number of mapped reads for quality intervals

