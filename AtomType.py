import Graph as gp
import re

class AtomType:
    """
    表示一个原子的类型信息，包括其杂化状态和与邻居的成键模式。
    
    初始化方式：
        通过化学环境签名字符串: "C.ar|1:H,ar:C.ar,ar:C.ar"
    """

    # 杂化后缀映射表
    _HYBRID_MAP = {
        '1': 'sp',
        '2': 'sp2',
        '3': 'sp3',
        'ar': 'aromatic'
        # 可在此扩展更多，如 'am' -> 'sp2' (amide), 'pl3' -> 'sp2' 等
        # 目前仅支持常见的几种
    }

    C_sp3 = {
        
    }



    def __init__(self, environment_signature=None):
        """
        初始化 AtomType 实例。

        参数:
            environment_signature (str): 化学环境签名列表, 其内部元素为signature字符串
            signature (str): 化学环境签名，格式如 "C.3|1:H,1:H,1:C.3"
            graph (nx.Graph): 分子图（用于从图直接构建）
            atom_id (int): 原子ID(配合 graph 使用）
        """        
        self.atom_symbol = None
        self.hybridization = None
        self.bonding_pattern = []  # 与邻居的成键模式列表

        if environment_signature:
            self._parse_signature(environment_signature)






if __name__ == "__main__":
    # 读取mol2文件
    mol2_graph = gp.parse_mol2_file("../PI-20.mol2")
    # 获取原子环境
    NeighborTree = gp.get_neighbors_tree(mol2_graph)  
    # 转换为原子类型的邻居树
    signatures =  gp.neighbor_tree_to_signature(NeighborTree, mol2_graph)
    print(signatures[31])