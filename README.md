# OPol

用于快速生成超大分子量全原子聚合物力场的开源工具包

输入文件为.mol2，输出为.itp，力场为OPLS-AA


#### 安装教程

1.  使用conda或pip安装networkx（建议使用3.5及以上版本）
```bash
conda install -c conda-forge networkx==3.5 
```
或者
```bash
pip install networkx==3.5
```
2.  拷贝master分支的opol.py文件至工作目录
3.  对于需要自定义的可以使用git下载
```bash
mkdir OPol
cd OPol
git clone https://gitee.com/liiiiichen/OPol.git
```

#### 使用说明

1.  在工作目录直接使用python命令运行即可，会在mol2目录输出同名.itp文件
```python /path/to/opol.py /path/to/filename.mol2```



