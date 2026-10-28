# **FASTA Analyzer**

## **Description**
This Python script analyzes a FASTA file to count nucleotides and locate segments of unknown bases (N) in order to provide readable statistics for genome analysis.

## **Features**
- Outputs number of each nucleotide: A, C, G, T, N 
- Detects all N segments and prints:  
  - Segment number  
  - Start index  
  - Length  
- Case-insensitive  
- Time efficient by uppercasing sequences once per record.  

## **Usage**
1. Download genome_analysis.py and test.fasta from the GitHub repository, or use your own FASTA file.
2. Place your FASTA file in the same directory as the script, or provide the full path to it.
3. Run the script:
   ```bash
   python genome_analysis.py
4. When asked, enter the FASTA file name:
   ```bash
   Enter FASTA file name: test.fasta
