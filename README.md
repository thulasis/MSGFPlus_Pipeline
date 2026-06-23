# MS-GF+ PIPELINE
* A Pipeline developed & Optimized for metaproteomic searches along with conventional single organiss database search
  
* The pipeline needs thirdparty dependencies
  
  * ThermoRawFileParser (https://github.com/compomics/ThermoRawFileParser)
    
  * MS-GF+ search engine - Uploaded as MSGFPlus.jar
    
  * PHRP (https://github.com/PNNL-Comp-Mass-Spec/PHRP)
    
  * MASIC (https://github.com/PNNL-Comp-Mass-Spec/MASIC)

## How to configure Pipeline

* Download the MSGFPlus_Pipeline into local Linux/Mac OS System
 
* Download and place the third party dependencies inti MSGFPlus_pipeline directory

* Creat conda environment msgfplus

  ```
  conda create -n msgfplus -c conda-forge python=3.12

  conda activate msgfplus

  conda install -c conda-forge biopython mono openjdk=17

  conda install -c bioconda pyteomics

  pip install numpy pandas matplotlib

  ```
  
