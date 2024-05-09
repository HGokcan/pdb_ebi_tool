#to search cofactor PLP which is annotated with different 3 letter codes in pdb
echo "Searching cofactor PLP which is annotated with different 3 letter codes in pdb"
echo "python pdb_ebi_tools.py --search cofactor --organic plp --ctype letter --silent"
echo "   output: plp_three_letter_codes.json"
echo ""
python ../../pdb_ebi_tools.py --search cofactor --organic plp --ctype letter --silent
echo ""
echo "---------------------------------------------------------------------------------"
echo ""

#to search pdb files containing a compound which is annotated as plp
echo "Searching pdb files containing a compound which is annotated as plp"
echo "python pdb_ebi_tools.py --search molinpdb --organic plp --ctype letter --silent"
echo "   output: plp_pdb_ids.json"
echo ""
python ../../pdb_ebi_tools.py --search molinpdb --organic plp --ctype letter --silent 
echo ""
echo "---------------------------------------------------------------------------------"
echo ""

#to get uniprot id and identifier
echo "Searching uniprot id and identifier for 1ohv"
echo "python pdb_ebi_tools.py --search uniprot --pdbid 1ohv"
echo ""
python ../../pdb_ebi_tools.py --search uniprot --pdbid 1ohv
echo ""
echo "---------------------------------------------------------------------------------"
echo ""

#to get EC number and map
echo "Searching EC number of 1ohv"
echo "python pdb_ebi_tools.py --search ec --pdbid 1ohv --silent"
echo "   output: 1ohv_EC_SIFT_mapping.json"
echo ""
python ../../pdb_ebi_tools.py --search ec --pdbid 1ohv --silent
echo ""
echo "---------------------------------------------------------------------------------"
echo ""
      
#to search pdb for ligands/molecules/cofactors
echo "Searching pdb for ligands/molecules/cofactors in 1ohw"
echo "python pdb_ebi_tools.py --search liginfo --pdbid 1ohw --silent "
echo "   output: 1ohw_ligands.json"
echo ""
python ../../pdb_ebi_tools.py --search liginfo --pdbid 1ohw --silent       
echo ""
echo "---------------------------------------------------------------------------------"
echo ""
       
#to search pdb specifically for cofactors
echo "Searching pdb specifically for cofactors in 1ohw"
echo "python pdb_ebi_tools.py --search cofactinfo --pdbid 1ohw --silent"
echo "   output: 1ohw_cofactors.json"
echo ""
python ../../pdb_ebi_tools.py --search cofactinfo --pdbid 1ohw --silent    
echo ""
echo "---------------------------------------------------------------------------------"
echo ""

   

