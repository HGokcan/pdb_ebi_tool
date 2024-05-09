import urllib.request as urllib2
import requests
import json
import argparse
import io
import os
import shutil

def copy_dir(src, dst):
    #dst.mkdir(parents=True, exist_ok=True)
    if(not os.path.exists(dst)): os.mkdir(dst)
    
    for item in os.listdir(src):
        s = src+'/'+item
        d = dst+'/'+item
        if os.path.isdir(s):
            copy_dir(s, d)
        else:
            shutil.copy2(str(s), str(d))
            
class pdb_to_pub():
    def __init__(self, 
                 pdbid=None,silent=True,
                 writejson=False):
                 
        self.pdbid=pdbid
        self.silent=silent
        self.out_papers=dict()
        self.csvfile=self.pdbid+'_publications.csv'
        self.writejson=writejson

    """
    #CREATE CSV TO HTML
    """        
    def csv_to_html(self):        
        #CREATE CSV TO HTML
        file_path = os.path.realpath(__file__)
        absp=os.path.abspath(os.path.join(file_path, os.pardir))
        htmldir=os.path.join(absp,"csv-to-html-table")
        
        htmlhead=self.csvfile.split('.')[0] #pdbid,htmlhead
        dest=os.getcwd()+'/'+htmlhead
        copy_dir(htmldir,dest)
        
        htmlfile=dest+'/index.html'
        csvdest=dest+'/data/'+self.csvfile
        shutil.copy2(self.csvfile,csvdest)
        
        with open(htmlfile, 'r') as file:
             filedata = file.read()
        
        # Replace the target string
        filedata = filedata.replace('MYTITLE', htmlhead)
        filedata = filedata.replace('INPUTCSVFILE', htmlhead)
        # Write the file out again
        os.remove(htmlfile)
        with open(htmlfile, 'w') as file:
             file.write(filedata)
  
        print('Full list of publications can be found in: %s'%(self.csvfile))
        
        print('IN ORDER TO VIEW CSV FILE IN HTML FORMAT')
        print('RUN: python -m http.server')
        print('THEN NAVIGATE TO http://localhost:8000/')
        
        
    """
    #WRITE CSV FILE
    """        
    def write_csv(self):
        import csv,os
        
        c_keys=['pubmed_id','doi','type',
                'keywords','title','authors',
                'journal','volume','issue',
                'year','pages','citation_count',
                'associated_entries']
    
        csv_columns=[[],[],[],[],[],[],[],[],[],[],[],[],[]]
        for pubmed,paper in self.out_papers.items():
            csv_columns[0].append(pubmed)
            csv_columns[1].append(paper['doi'])            
            csv_columns[2].append(paper['type'])  
            csv_columns[3].append(paper['keywords'])
            csv_columns[4].append(paper['title'])
            csv_columns[5].append(paper['authors'])
            csv_columns[6].append(paper['journal'])
            csv_columns[7].append(paper['volume'])
            csv_columns[8].append(paper['issue'])
            csv_columns[9].append(paper['year'])
            csv_columns[10].append(paper['pages'])
            csv_columns[11].append(paper['citation_count'])
            csv_columns[12].append(paper['associated_entries'])
                        
        with open(self.csvfile, 'w') as myfile:
             wr = csv.writer(myfile)
             wr.writerow(('pubmed_id','doi','type',
                          'keywords','title','authors',
                          'journal','volume','issue',
                          'year','pages','citation_count',
                          'associated_entries'))

             for i,row in enumerate(csv_columns[0]):
                 wr.writerow((csv_columns[0][i],csv_columns[1][i],csv_columns[2][i],
                              csv_columns[3][i],csv_columns[4][i],csv_columns[5][i],
                              csv_columns[6][i],csv_columns[7][i],csv_columns[8][i],
                              csv_columns[9][i],csv_columns[10][i],csv_columns[11][i],
                              csv_columns[12][i]))
             myfile.close()        
             
             
    
    """
    #GET DOI AND ABSTRACTS
    """        
    def metapub_tool(self):
        from metapub.convert import pmid2doi
        from metapub import PubMedFetcher

        #if we have some other keywords we can check 
        #add them to search lists below
        comp_search_list_multi=['molecular dynamics', 
                                'molecular dynamic',
                                'molecular mechanics',
                                'quantum mechanics/molecular mechanics',
                                'quantum mechanics', 
                                'quantum mechanical', 
                                'density functional theory',
                                'virtual screening',
                                'bioinformatic analysis',
                                'in silico']

        comp_search_list_single=['computational', 
                                 'md', 
                                 'simulation',
                                 'simulations',
                                 'mm',
                                 'qm/mm','qm', 'dft', 
                                 'docking',
                                 'bioinformatic',
                                 'bioinformatics']

        fetcher = PubMedFetcher()
        
        for pubmed_id, val in self.out_papers.items():
            if(pubmed_id!='XXXXX'):
               atitle=str(self.out_papers[pubmed_id]['title']).lower()
               atitle_split=atitle.split()
               atitle_list=[txt.strip().lower() for txt in atitle_split]

               comp_res_multi=[stext for stext in comp_search_list_multi if  stext in atitle]
               comp_res_single=[stext for stext in comp_search_list_single if  stext in atitle_list]
               #print(pubmed_id)
               article = fetcher.article_by_pmid(pubmed_id) 

               if(article.doi is not None):
                  self.out_papers[pubmed_id]['doi']=article.doi
               
               if(article.abstract is not None and 
                  self.out_papers[pubmed_id]['type']!='review'):

                  myabstract = str(article.abstract).lower()
                  abstract_split=myabstract.split()
                  abstract_list=[txt.strip().lower() for txt in abstract_split]

                  s1=[stext for stext in comp_search_list_multi if (stext in myabstract and stext not in comp_res_multi)]
                  s2=[stext for stext in comp_search_list_single if (stext in abstract_list and stext not in comp_res_single)]
                  comp_res_multi.extend(s1)
                  comp_res_single.extend(s2)
                   
                  #comp_res_multi =[stext for stext in comp_search_list_multi if  stext in myabstract]
                  #comp_res_single=[stext for stext in comp_search_list_single if  stext in abstract_list]

                  if(len(comp_res_multi)>0 or len(comp_res_single)>0):
                     comp_res_multi.extend(comp_res_single)
                     keywords=','.join(comp_res_multi)
                  else:  
                 
                     keywords=''  
           
                  self.out_papers[pubmed_id]['keywords']=keywords       
            
               elif( self.out_papers[pubmed_id]['type']=='review'):  self.out_papers[pubmed_id]['keywords']='review'              
               else: self.out_papers[pubmed_id]['keywords']=''  


            else:
               self.out_papers[pubmed_id]['doi']=''
               self.out_papers[pubmed_id]['keywords']=''
               
               
        #result=json.dumps(self.out_papers,sort_keys=False, indent=4)
        #print(result)   
        #return self.out_papers         

    """
    # GET ASSOCIATED PUBLICATIONS
    """       
    def get_associated(self,pretty=True,pdbid=None): 
     
        if(pdbid is None):
           pdbid=self.pdbid
           
        #self.out_papers=dict()
        
        #associated publication
        SERVER_URL="https://www.ebi.ac.uk/pdbe/api/pdb/entry/publications/"
        full_url = "%s/%s?pretty=%s" % (SERVER_URL,pdbid, str(pretty).lower())
        
        if(not self.silent):
           print("This is the url string for associated publications:\n{}".format(full_url))
        
        json_results = requests.get( full_url ).json()
        papers=json_results[pdbid]
        
        key2sel=["doi", "title"]
        
        for paper in papers:
            #print(paper.keys())
            cdict=dict()
            
            mykey=paper['pubmed_id']
            if('pubmed_id' not in paper.keys()):
               mykey='XXXXX'
            else:
               if(paper['pubmed_id'] is None):
                  mykey='XXXXX'
                  
             
            if('doi' in paper.keys()): cdict['doi']=paper['doi']
            if('type' in paper.keys()): 
                if(paper['type']=='J'):cdict['type']='article' 
                elif(paper['type']=='R'):cdict['type']='review'
                else: cdict['type']=''
            else:
                cdict['type']=''

            cdict['keywords']=''
            if('title' in paper.keys()):
               cdict['title']=paper['title']
            else:
               cdict['title']=''
                  
            a_list=''
            if('author_list' in paper.keys()):
               for ii,author in enumerate(paper['author_list']):
                   aname=author['full_name']+'.'
                   if( ii<(len(paper['author_list']))-1):
                       aname=aname+', '
                    
                   a_list=a_list+aname    
    
            
            cdict['authors']=a_list #paper['author_list']
            
            if('journal_info' in paper.keys()):
               ji_dict=paper['journal_info']
               cdict['journal']=ji_dict['pdb_abbreviation']
               cdict['volume']=ji_dict['volume']
               if('issue' in ji_dict.keys()): cdict['issue']=ji_dict['issue']
               cdict['year']=ji_dict['year']
               cdict['pages']=ji_dict['pages']
               cdict['citation_count']=None #'associated publication'

            else:

               cdict['journal']=''
               cdict['volume']=''
               cdict['issue']=''
               cdict['year']=''
               cdict['pages']=''
               cdict['citation_count']=None #'associated publication'
                              
                  
            if('associated_entries' in paper.keys()):  
               if(paper['associated_entries'] is not None):    
                  cdict['associated_entries']=pdbid+','+paper['associated_entries'] 
                  
               else:
                  cdict['associated_entries']=pdbid      
            else:
               cdict['associated_entries']=pdbid
                                                         
            self.out_papers[mykey]=cdict

        return self.out_papers                 


    """
    # GET RELATED PUBLICATIONS
    """  
    def get_related(self,pretty=True,pdbid=None):
    
        if(pdbid is None):
           pdbid=self.pdbid
                
        #related publication
        SERVER_URL = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/related_publications/"
     
        full_url = "%s/%s?pretty=%s" % (SERVER_URL,pdbid, str(pretty).lower())

        # e.g. for PDB id. 1ivv we get:
        if(not self.silent):
            print("This is the url string for related publications:\n{}".format(full_url))

        #This calls the information back from the API using the 'requests' module, and converts it to json format 
        json_results = requests.get( full_url ).json() 

        # pull out the publications for this PDB id:
        papers = json_results[pdbid] 
        for key,val in papers.items():

            for key2,val2 in val.items():
                
                if(key2=='Articles'): myjtype='article'
                if(key2=='Reviews'): myjtype='review'
                for paper in val2:
                    if(paper['pubmed_id'] not in self.out_papers.keys()):
                       cdict=dict() 
                       if('doi' in paper.keys()):cdict['doi']=paper['doi']
                       else: cdict['doi']=''
                       cdict['type']=myjtype
                       cdict['keywords']=''
                     
                       cdict['title']=paper['title']
                       cdict['authors']=paper['authors']#.replace(',',";")
                     
                    
                       cdict['journal']=paper['journal']
                       cdict['volume']=paper['volume']
                       if('issue' in paper.keys()):cdict['issue']=paper['issue']
                       else: cdict['issue']=''                  
                       cdict['year']=paper['year']
                       cdict['pages']=paper['pages']
                       if('cited_by_count' in paper.keys()):
                          cdict['citation_count']=int(float(paper['cited_by_count']))
                       else: cdict['citation_count']=None
                       
                       cdict['associated_entries']=''
                        
                       mykey=paper['pubmed_id']

                       #print(cdict.keys())
                       if( len(cdict.keys())!=0 ):    
                          self.out_papers[mykey]=cdict    
    
                   
    """
    # GET RELATED PUBLICATIONS
    """       
    def get_publications(self,pretty=True):


        self.get_associated()
        #result=json.dumps(self.out_papers,sort_keys=False, indent=4)     
        #print(result) 
                     
        #check if there are other associated pdbid's 
        for pid,jinfo in self.out_papers.items():
            #print(jinfo['associated_entries'])
            if(len(jinfo['associated_entries'])>1):
               associated_entries=jinfo['associated_entries'].split(',')
               other_associated_entries=[e.strip() for e in associated_entries if e!=self.pdbid]
               
        self.get_related()

        #result=json.dumps(self.out_papers,sort_keys=False, indent=4)     
        #print(result) 
        
        #if there are other associated pdbid's, then get their related papers too
        if(len(other_associated_entries)!=0):
           for pdbid in other_associated_entries:
               self.get_related(pdbid=pdbid)

        
        print('Fetching article information with metapub.')
        print('This can take a couple of minutes depending on the number of publications found\n')
        print('Warning: Sometimes metapub returns with the following error:')
        print('         Error parsing response object from NCBI: Document is empty')
        print('         Almost always re-running fixes this issue.')
        
        self.metapub_tool()
        
        self.write_csv()
        
        self.csv_to_html()

        if(self.writejson):
           try:
              to_unicode = unicode
           except NameError:
              to_unicode = str 
              
           if(not self.silent):   
              print('Publications can be found in:')   
           ########################################################    
           jsonf=self.pdbid+'_publications.json'
           with io.open(jsonf, 'w', encoding='utf8') as outfile:
               str_ = json.dumps(self.out_papers,
                                 indent=4, 
                                 sort_keys=False,
                                 separators=(',', ': '), 
                                 ensure_ascii=False)
               outfile.write(to_unicode(str_))
        

        return self.out_papers
          
        
#pdbid='1ohw'        
#get_pub=pdb_to_pub(pdbid=pdbid)
#get_pub.get_publications()

        

                  
                 