    Usage:
    
    to search cofactor PLP (and derivatives) which is annotated with different 3 letter codes in pdb
       python pdb_ebi_tools.py --search cofactor --organic plp --ctype letter --silent
 
    to search pdb files containing a compound which is annotated as plp
       python pdb_ebi_tools.py --search molinpdb --organic plp --ctype letter --silent  
       
    to get publications citing 1ohv
       python pdb_ebi_tools.py --search publication --pdbid 1ohv --silent
       
       Warning: Originally fetched data for publications mostly do not have DOI.
                Since the code searches the DOI that matches the PUBMED ID, 
                depending on the number of publications which doesnt have DOI 
                in the fetched data, this process can take a couple of minutes. 
                
    
    to get uniprot id and identifier
       python pdb_ebi_tools.py --search uniprot --pdbid 1ohv
 
    to get EC number and map
       python pdb_ebi_tools.py --search ec --pdbid 1ohv --silent
      
    to search pdb for ligands/molecules/cofactors
       python pdb_ebi_tools.py --search liginfo --pdbid 1ohw --silent       
       
    to search pdb specifically for cofactors
       python pdb_ebi_tools.py --search cofactinfo --pdbid 1ohw --silent       

    to search pdb and get all available info that can be done separately as shown above
       python pdb_ebi_tools.py --search all --pdbid 1ohv 


    If publicatations are requested (search type all or publication)  
    apart from a csv file an HTML table is also created using
    https://github.com/derekeder/csv-to-html-table
    
    In order to view the publications in HTML format
        1. RUN: python -m http.server
        2. NAVIGATE TO http://localhost:8000/   
