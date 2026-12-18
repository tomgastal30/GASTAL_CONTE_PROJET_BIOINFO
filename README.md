# Bioinfo Project

**GASTAL CONTE**  
**15/12/2026**  
**HAI724I**

---

## Running the script

There are several possible options for running our script.

| Option | Description |
|---|---|
| `-h` / `--help` | To have description about the options, like here |
| `-i` / `--input` | To insert a file |
| `-o` / `--output` | To put a text file that will contain all your results |

```bash
python3 script.py [-h / --help] -i 'INPUT.sam' [-o/ --output 'OUTPUT.txt']
```

## Project description

In this project, we perform the analysis of a mapping Sam file.

In the beginning of the program, you can choose if you want to give a maximum quality limit to filter the data or not.

To do so, we program a Python code with several functions to have information about the reads.

These functions are used to:

- Count the number of mapped reads for each flag.
- Give functional information about each flag.
- Count the number of mapped reads based on the Cigar, which is an alignment quality indicator.
  - In addition, you can choose if you want the program to generate a graph of the distribution of the number of reads per indel percentages.
- Count the number of mapped reads for quality intervals.
  - In addition, you can choose if you want the program to generate a graph of the distribution of the number of reads per quality interval.

## Requirements

- Python 3
- matplotlib

To install the required Python module, run:

```bash
python3 -m pip install -r requirements.txt
```

