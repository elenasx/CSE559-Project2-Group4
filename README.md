# CSE559-Project2-Group4
## Project 2 - E3 Ubiquitin-Ligase Substrate Recognition: What Do Different Representations Capture? 

### results Folder
**E3 Table**
- Entry | Gene Symbol | UniProt accession | Isoform | E3-ome class | Sequence
- Contains both csv file and txt/markdown file for better readability.

**E3-Substrate Pair Table**
- Entry | E3 Uniprot Accession | Substrate UniProt Accession | Chain | Source | OriginalRecord | PubMed ID(s)
- Contains both csv file and txt/markdown file for better readability.


### source Folder
**e3table.py**
- Contains python program to generate standard E3 table and E3-Substrate pair table. 

**knn.py**
- Contains python program to calculate kNN using tables generated in e3table.py
