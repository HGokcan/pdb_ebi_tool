import urllib.request as urllib2
import requests
import json
import argparse
import io
import os
import shutil
from pdb_to_pub import pdb_to_pub

            
class pdb_ebi_tools():
    def __init__(self, 
                 pdbid=None, 
                 cofactor_3L=None,
                 cofactor_name=None,
                 getval='uniprot',
                 writejson=True,
                 silent=True):
                 
                 
        self.pdbid=pdbid
        self.silent=silent
        self.cofactor_3L=cofactor_3L
        self.cofactor_name=cofactor_name
        self.getval=getval
        self.writejson=writejson
        
        if(self.pdbid is not None):
           self.pdbid=str(self.pdbid.lower())
           
        if(self.cofactor_3L is not None): 
           self.cofactor_3L=str(self.cofactor_3L.lower())
                     
        if(self.cofactor_name is not None): 
           self.cofactor_name=str(self.cofactor_name.lower())
                      

    """
    # GET UNIPROT ID
    """  
    
    def get_uniprot_id(self, pretty=True):
        SERVER_URL = "https://www.ebi.ac.uk/pdbe/api"
        UNIPROT = "/mappings/uniprot"

        full_url = "%s/%s/%s?pretty=%s" % (SERVER_URL, UNIPROT, self.pdbid, str(pretty).lower())
        if(not self.silent):
           print("This is the url string:\n{}".format(full_url))

        try: 
           json_results = requests.get( full_url ).json() 
    
           # pull out the UniProt id. for this PDB id:
           uniprot_id = json_results[self.pdbid] 
           uniprot_id2 = uniprot_id["UniProt"]
           uniprot_id3 = list(uniprot_id2.keys()) # a list of the UniProt ids. for this input PDB id.

           if(len(uniprot_id3)==0):
               return None,None
           else:
              uniprot_id4 = uniprot_id3[0]
              x=uniprot_id2[uniprot_id4]
              try:
                identifier=x["identifier"]
              except:
                identifier=None  
    
           return uniprot_id4,identifier


        except:
           print('can not find uniprot id')
           return None,None
           
           
    """
    GET EC NUMBERS
    """    
    def get_ec_number(self,pretty=True):
        SERVER_URL = "https://www.ebi.ac.uk/pdbe/api/mappings/"
        full_url = "%s/%s?pretty=%s" % (SERVER_URL,self.pdbid, str(pretty).lower())

        if not self.silent:
           print("This is the url string for associated publications:\n{}".format(full_url))

        try:   
           json_results = requests.get( full_url ).json()
           pdb_results=json_results[self.pdbid]
           ec_results=pdb_results['EC']
    
           ec_numbers=list(ec_results.keys())
           ec_no=str(ec_numbers[0]).split('.')[0]+'.'+str(ec_numbers[0]).split('.')[1]

           pdb_ec_dict=dict()
           pdb_ec_dict[self.pdbid]=ec_results

           if(self.writejson):
              try:
                 to_unicode = unicode
              except NameError:
                 to_unicode = str 
              
              jsonf=self.pdbid+'_EC_SIFT_mapping.json'
              print('%-30s: %s'%('EC details can be found in',jsonf))

              with io.open(jsonf, 'w', encoding='utf8') as outfile:
                  str_ = json.dumps(pdb_ec_dict,
                                    indent=4, 
                                    sort_keys=False,
                                    separators=(',', ': '), 
                                    ensure_ascii=False)
                  outfile.write(to_unicode(str_))

           if(not self.silent):
              result=json.dumps(pdb_ec_dict,sort_keys=False, indent=4)     
              print(result) 
                                 
           return pdb_ec_dict,ec_numbers,ec_no 
 
        except:
           print('cannot find EC details')
           return None,None,None        
         
    """
    # GET COFACTOR ANNOTATIONS
    """  

    def get_cofactor(self,pretty=True):
    
        SERVER_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/compound/cofactors"

        full_url=SERVER_URL
        if not self.silent:
           print("This is the url string for associated publications:\n{}".format(full_url))
           
        json_results = requests.get( full_url ).json()

        cofactors=dict()
        cofactor_name_list=[]

        for keys,vals in json_results.items():
            if(keys!="NA"):
               ckey=str(keys).lower()
               
               #if user gives cofactor name
               if(self.cofactor_name is not None):
                  json_head=self.cofactor_name
                  if(self.cofactor_name==ckey):
                     x=vals[0]['cofactors']
                     xx=[str(c).lower() for c in x]
                     cofactors[ckey]=xx
                     cofactor_name_list.extend(xx) 
                    
               #if user gives cofactor 3 letter
               elif(self.cofactor_3L is not None):
                     json_head=self.cofactor_3L
                     x=vals[0]['cofactors']
                     xx=[str(c).lower() for c in x]
                     if(self.cofactor_3L in xx):
                        cofactors[ckey]=xx
                        cofactor_name_list.extend(xx) 
                     
               #if user want to get all of it
               else:      
                  json_head='COFACTORS'
                  x=vals[0]['cofactors']
                  xx=[str(c).lower() for c in x]
                  cofactors[ckey]=xx
                  cofactor_name_list.extend(xx) 
         
        if(len(cofactor_name_list)==0):
           if(self.cofactor_name is not None):
               print('Cannot find cofactor named as %s'%(self.cofactor_name))    
               return None,None 
               
           elif(self.cofactor_3L is not None):
               print('Cannot find cofactor with 3 letter code as %s'%(self.cofactor_3L))
               return None,None

        if(self.writejson):
              try:
                 to_unicode = unicode
              except NameError:
                 to_unicode = str 
              
              jsonf=json_head+'_three_letter_codes.json'
              print('  %-30s: %s'%('Cofactor list can be found in',jsonf))

              with io.open(jsonf, 'w', encoding='utf8') as outfile:
                  str_ = json.dumps(cofactors,
                                    indent=4, 
                                    sort_keys=False,
                                    separators=(',', ': '), 
                                    ensure_ascii=False)
                  outfile.write(to_unicode(str_))
                                                                         
        return cofactors,cofactor_name_list


    """
    GET COFACTORS IN PDB
    """
    def get_pdb_cofactor(self,in_call=False,pretty=True):
    
        SERVER_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/cofactor"
        full_url = "%s/%s?pretty=%s" % (SERVER_URL,self.pdbid, str(pretty).lower())
        
        if(not self.silent):
           print("This is the url string for associated publications:\n{}".format(full_url))
    
        try:
            
           json_results = requests.get( full_url ).json()

           if(len(json_results)!=0):
               
              pdb_results=json_results[self.pdbid]

              x=[]
              cof_dict=dict()
              for cof in pdb_results:
                  cdict=dict()
                  if(cof['chem_comp_id'] not in x):
                      x.append(cof['chem_comp_id'])
                      #cdict[cof['chem_comp_id']]=cof['chem_comp_id']
                      cdict['chem_comp_name']=cof['chem_comp_name']
                      cdict['class']=cof['class']
                      cof_dict[cof['chem_comp_id']]=cdict
            
            
              pdb_cof_dict=dict()
              pdb_cof_dict[self.pdbid]=cof_dict
              #print(json.dumps(pdb_cof_dict,sort_keys=False, indent=4))
 
              if(self.writejson and not in_call):
                 try:
                    to_unicode = unicode
                 except NameError:
                    to_unicode = str 

                 jsonf=self.pdbid+'_cofactors.json'
                 print('  %-30s: %s'%('Cofactors can be found in',jsonf))
                 with io.open(jsonf, 'w', encoding='utf8') as outfile:
                     str_ = json.dumps(pdb_cof_dict,
                                       indent=4, 
                                       sort_keys=False,
                                       separators=(',', ': '), 
                                       ensure_ascii=False)
                     outfile.write(to_unicode(str_))
               
    
     
           else:
              if(not self.silent):
                 print('There is no cofactor in pdb %s'%(self.pdbid)) 
              x=[]
              pdb_cof_dict=dict()        
               
        except:
           if not self.silent:
              print('Cannot find cofactor in pdb %s'%(self.pdbid)) 
           x=[]
           pdb_cof_dict=dict()

        return x,pdb_cof_dict 
              
                           
    """
    GET LIGANDS/MOLECULES/COFACTORS IN PDB
    """
    def get_pdb_ligands(self,pretty=True):
        SERVER_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/ligand_monomers/"
        full_url = "%s/%s?pretty=%s" % (SERVER_URL,self.pdbid, str(pretty).lower())

        if(not self.silent):
           print("This is the url string for associated publications:\n{}".format(full_url))
     
        try:
        
           json_results = requests.get( full_url ).json()
           
           if(len(json_results)!=0): 
              #print(len(json_results[self.pdbid]),len(json_results)) 
              if(len(json_results[self.pdbid])!=0): 
                 
                 pdb_results=json_results[self.pdbid]

                 cofactor_list,_dict=self.get_pdb_cofactor(in_call=True)

                 if(len(cofactor_list)!=0):
                    cofactor_dict=_dict[self.pdbid]
                
                 x=[]
                 lig_dict=dict()
                 for lig in pdb_results:
                     cdict=dict()
                     if(lig['chem_comp_id'] not in x):
                         x.append(lig['chem_comp_id'])
                         cdict['chem_comp_name']=lig['chem_comp_name']
                         cdict['carbohydrate_polymer']=lig['carbohydrate_polymer']
                         if(lig['chem_comp_id'] in cofactor_list):
                             cdict['cofactor']=True
                             cdict['cofactor_class']=cofactor_dict[lig['chem_comp_id']]["class"]
                         else:
                             cdict['cofactor']=False
                             cdict['cofactor_class']=""

                         lig_dict[lig['chem_comp_id']]=cdict
                 
                 pdb_lig_dict=dict()
                 
                 pdb_lig_dict[self.pdbid]=lig_dict
                 
                 if(self.writejson):
                    try:
                       to_unicode = unicode
                    except NameError:
                       to_unicode = str 
                 
                    jsonf=self.pdbid+'_ligands.json'
                    print('  %-30s: %s'%('Ligands and/or cofactors can be found in',jsonf))
                    with io.open(jsonf, 'w', encoding='utf8') as outfile:
                        str_ = json.dumps(pdb_lig_dict,
                                          indent=4, 
                                          sort_keys=False,
                                          separators=(',', ': '), 
                                          ensure_ascii=False)
                        outfile.write(to_unicode(str_))

              else:     
                 if(not self.silent): 
                    print('There is no ligand in pdb %s'%(self.pdbid))
                    
                 x=[]
                 pdb_lig_dict=dict() 
          
           else:
              if(not self.silent):
                 print('There is no ligand in pdb %s'%(self.pdbid))
                 
              x=[]
              pdb_lig_dict=dict() 
    
        except:
            if(not self.silent):
               print('Cannot find ligands in pdb %s'%(self.pdbid))  
                 
            x=[]
            pdb_lig_dict=dict()
        
        return x,pdb_lig_dict

    
    """
    PDB IDs where a molecule appers
    """
    def get_compound_pdb(self,pretty=True):
    
        SERVER_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/compound/in_pdb"
 
        full_url="%s/%s?pretty=%s" % (SERVER_URL,self.cofactor_3L, str(pretty).lower())
        if not self.silent:
           print("This is the url string for associated publications:\n{}".format(full_url))

        try:
           json_results = requests.get( full_url ).json()
           
           if(self.writejson):
              try:
                 to_unicode = unicode
              except NameError:
                 to_unicode = str 
              
              jsonf=self.cofactor_3L+'_pdb_ids.json'
              print('  %-30s: %s'%('PDB ids can be found in',jsonf))

              with io.open(jsonf, 'w', encoding='utf8') as outfile:
                  str_ = json.dumps(json_results,
                                    indent=4, 
                                    sort_keys=False,
                                    separators=(',', ': '), 
                                    ensure_ascii=False)
                  outfile.write(to_unicode(str_))

           return json_results 
        except:
           print('cannot find %s'%(compound_3L)) 

        
    def get_all_info(self):    
            
            
            pdbdict=dict()

            uid,identifier=self.get_uniprot_id()
            _d={'uniprot_id':uid, 'identifier':identifier}
            pdbdict[self.pdbid]=[]
            pdbdict[self.pdbid].append(_d)

            pdb_ec_dict,ec_numbers,ec_no=self.get_ec_number()
            _d={'ec_numbers':ec_numbers}
            pdbdict[self.pdbid].append(_d)   

            ligand_list,ligand_dict=self.get_pdb_ligands()
            
            #these are some basic ions/molexules that exists in many pdbs
            #so I do not want them in my json files
            #can add more later
            exclude_list=['ACT','GOL',
                          'MN','MG','CA','K','FE','CL'
                          'ZN','NA','I','BR','PO4','SO4']
                          
            lig_finished=[]
            _dd={'ligands':[]}
            if(len(ligand_list)!=0):
               
               for pid,val in ligand_dict.items():
                   for lig,vals in val.items():
                      
                      if(lig not in exclude_list and lig not in lig_finished):
                      
                         lig_finished.append(lig)

                         _d={lig:vals}
                      
                         self.cofactor_3L=str(lig).lower()
                   
                         if(vals['cofactor']):
                       
                             cofactors,cofactor_name_list=self.get_cofactor()
                             _d[lig]['other_annotations']=cofactor_name_list

                         lpdblist=self.get_compound_pdb()
                         lig_pdblist=lpdblist[lig]
                         _d[lig]['appearing_pdbid']=lig_pdblist

                         _dd['ligands'].append(_d)
                         pdbdict[self.pdbid].append(_dd)


            #publication_list=self.run_pub()
            get_pub=pdb_to_pub(pdbid=self.pdbid,
                               silent=self.silent,
                               writejson=False)
            publications=get_pub.get_publications()

            _dd['publications']=publications
            
            """
            _dd={'publications': {'associated_publications':None,
                                  'citing_articles': None,
                                  'citing_reviews': None,
                                  'uniprot_publications_articles': None,
                                  'uniprot_publications_reviews': None,
                                  'no_cite_articles':None,
                                  'no_cite_reviews':None}}
                                  
            _dd['publications']['associated_publications']=publication_list[0]
            _dd['publications']['citing_articles']=publication_list[3]
            _dd['publications']['citing_reviews']=publication_list[4]            
            _dd['publications']['uniprot_publications_articles']=publication_list[5]     
            _dd['publications']['uniprot_publications_reviews']=publication_list[6]
            _dd['publications']['no_cite_articles']=publication_list[1]
            _dd['publications']['no_cite_reviews']=publication_list[2]
            """

            maindict={self.pdbid:{'uniprot_id':None, 
                                  'identifier':None,
                                  'ec_numbers':None,
                                  'ligands': None,
                                  'publications':None}}

            for i,d in enumerate(pdbdict[self.pdbid]):
                for key,val in d.items():
                    if(key in maindict[self.pdbid].keys()):
                       maindict[self.pdbid][key]=val
                       
            maindict[self.pdbid]['publications']=_dd['publications']
                       

            try:
               to_unicode = unicode
            except NameError:
               to_unicode = str 
           
            jsonf=self.pdbid+'_information.json'
            with io.open(jsonf, 'w', encoding='utf8') as outfile:
                str_ = json.dumps(maindict,
                                  indent=4, 
                                  sort_keys=False,
                                  separators=(',', ': '), 
                                  ensure_ascii=False)
                outfile.write(to_unicode(str_))

            print('Information can be found in %s'%(jsonf))    
    
    
    
          
    def run(self):
        #search types that require input pdb
        stypes_pdb=['uniprot', 'ec', 'publication', 'liginfo', 'cofactinfo']   
        
        if( self.getval in stypes_pdb and self.pdbid is None):
            print("please provide a pdb id")
            sys.exit(-1)
         
         
        #searches that require pdbid    
        if( self.getval=='publication' ): 
            #publication_dict=self.run_pub()
            get_pub=pdb_to_pub(pdbid=self.pdbid,
                               silent=self.silent,
                               writejson=self.writejson)
            publication_dict=get_pub.get_publications()
                    
        if( self.getval=='uniprot' ): 
            uid,identifier=self.get_uniprot_id()
            print('UNIPROT ID: %s'%(uid))
            print('INDENTIFIER: %s'%(identifier))

        if( self.getval=='ec' ): 
            pdb_ec_dict,ec_numbers,ec_no=self.get_ec_number()
            print('EC Numbers: ',ec_numbers)
            print('  Main sub-class: %s'%(ec_no))

        if( self.getval=='cofactinfo'): 
            cofactor_list,cofactor_dict=self.get_pdb_cofactor()

        if( self.getval=='liginfo'): 
            ligand_list,ligand_dict=self.get_pdb_ligands()

        #############     
        if( self.getval=='all'): 
            self.writejson=False
            self.silent=True
            self.get_all_info()
                                        
        #############    
        if( self.getval=='cofactor' ): 
            if(self.cofactor_name is not None and self.cofactor_3L is None):
               print("Getting all available cofactors")
            cofactors,cofactor_name_list=self.get_cofactor() 
            
            if(not self.silent):
               print('COFACTORS:')
               result=json.dumps(cofactors,sort_keys=False, indent=4)
               print(result)
               print('COFACTOR NAMES')
               print(cofactor_name_list)
            

        if( self.getval=='molinpdb' ): 
        
             pdblist=self.get_compound_pdb()
             if(not self.silent):
                result=json.dumps(pdblist,sort_keys=False, indent=4)     
                print(result) 
             """
             #print(pdblist)
             molinpdb_dict=dict()
             for key,vals in pdblist.items():
                 cdict=dict()
                 for pdb in vals:
                    self.pdbid=pdb
                    self.silent=True
                    print(self.pdbid)
                    uid,identifier=self.get_uniprot_id()
                    cdict[pdb]=[uid,identifier]
                 molinpdb_dict[key]=cdict
                 
             print('Compound %s appers in the following pdb {[uniprotid,identifier]}:'%(self.cofactor_3L))
             result=json.dumps(molinpdb_dict,sort_keys=False, indent=4)     
             print(result) 
             """


                       
if __name__ == '__main__':
    #https://github.com/derekeder/csv-to-html-table
    import textwrap
    import sys
    
    ht0=textwrap.dedent('''\
    Usage:
    
    to search cofactor PLP which is annotated with different 3 letter codes in pdb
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
          
       ''')
              
              
    #check: https://www.ebi.ac.uk/pdbe/api/compounds.html

    
    
    ht1=textwrap.dedent('''\
         - uniprot for ids,
         - ec for EC numbers,
         - publication for publications,
         - liginfo for information on ligand in a given pdb,
         - cofactinfo for information on cofactor in a given pdb,
         - cofactor for search all available 3 letter codes in PDBs,
         - molinpdb to retrieve pdbids for a given molecule with 3 letters,
         - or all for all info
         
         ''')

    ht2=textwrap.dedent('''\
         pdbid, must be provided when search options are
         - ec for EC numbers,
         - publication for publications,
         - liginfo for information on ligand in a given pdb,
         - cofactinfo for information on cofactor in a given pdb,
         - all for all info to be written to json file
         
         ''')

    ht3=textwrap.dedent('''\
         3 letter code to search for 
         - pdbids in which the organic molecule exists (search type molinpdb)
         - other annotations in pdb files (search type cofactor)
         
         must be provided if search type is cofactor or molinpdb
         
         ''')

    ht4=textwrap.dedent('''\
         to write json outputs. a value isnt needed. 
         default is true, when provided it is set to false.
         it is set to false when search type is all (will only write single json by default)
         
         ''')

    ht5=textwrap.dedent('''\
         default is false. provide to prevent program printing to stdout
         it is set to false by default when search type is all
         
         ''')
                                             
    parser = argparse.ArgumentParser(formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument('--search', type=str, default='uniprot', help=ht1)
    parser.add_argument('--pdbid', type=str, default=None,help=ht2)
    parser.add_argument('--organic', type=str, default=None,help=ht3)
    parser.add_argument('--ctype', type=str, default='letter')
    parser.add_argument('--write', action='store_false',help=ht4)
    parser.add_argument('--silent', action='store_true',help=ht5)
    parser.add_argument('--usage', action='store_true',help=ht0)
    cofactor_3L=None
    cofactor_name=None




    #available search types
    stypes=['uniprot', 'ec', 'publication', 'liginfo', 'cofactinfo',
            'cofactor', 'molinpdb', 'all']
                
    #search types that require input pdb
    stypes_pdb=['uniprot', 'ec', 'publication', 'liginfo', 'cofactinfo','all']
    
    args = parser.parse_args()
    
    if(args.usage):
       print(ht0)
       sys.exit(0)

    if(args.search not in stypes):
       print('search types can be uniprot, publication or cofactor')
       print('you provided %s'%(args.search))
       sys.exit(-1)
       
    if(args.organic is not None):
    
       if(args.search=='cofactor' and args.ctype=='name'): 
          cofactor_3L=None
          cofactor_name=str(args.organic)
          print(cofactor_name)
          
       elif(args.search=='molinpdb' and 
            (args.ctype!='3L' and args.ctype!='letter')): 
            
          print('search type is %s'%(args.search))
          print('ctype should be 3L or letter')
          sys.exit(-1)

       elif(args.ctype=='3L' or args.ctype=='letter'): 
          cofactor_3L=args.organic
          cofactor_name=None       
       
       else:
          print('ctype should be either name for name search, or ')
          print('3L or letter for 3 letter search')
          print('you provided %s',args.organic)
          sys.exit(-1)
          
       
    if(args.search in stypes_pdb):
       if(args.pdbid is None):
          print('to perform search with %s'%(args.search))
          print('provide a pdbid; --pdbid 1ivv')
          sys.exit(-1)
          
          
    
    
    ebitool=pdb_ebi_tools(pdbid=args.pdbid,
                          cofactor_3L=cofactor_3L,
                          cofactor_name=cofactor_name,
                          getval=args.search,
                          writejson=args.write,
                          silent=args.silent)


    ebitool.run()
    
    
    
