# LeeChain

A one-click toolkit for generating OPLS-AA force-field parameters of polymers

#### Install

1.  Install NetworkX via conda or pip (version 3.5 or higher recommended).
```bash
conda install -c conda-forge networkx==3.5 
```
or
```bash
pip install networkx==3.5
```
2.  Download/Copy the oops.py file from the master branch to your working directory.
3.  For customization, clone via git.
```bash
mkdir OOPs
cd OOPs
git clone https://gitee.com/liiiiichen/OOPS.git
```


#### Usage
Run it directly in the working directory with the Python command; a same-named .itp file will be generated in the mol2 folder.
```python /path/to/oops.py /path/to/filename.mol2```
