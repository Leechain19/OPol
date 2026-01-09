import Graph as gp
import json
from collections import defaultdict

# OPLS力场中原子类型到键类型的映射字典
# Mapping Dictionary from Atomic Type to Bond Type in OPLS Force Field
BondTypeDict = {
    # C
    'opls_145' : 'CA',   # ar
    'opls_145B': 'C!',
    'opls_754' : 'CZ',   # sp
    'opls_925' : 'CZ',
    'opls_929' : 'CZ',
    'opls_928' : 'CZ',
    'opls_927' : 'CZ',
    'opls_302' : 'CA',   # sp2
    'opls_267' : 'C',
    'opls_235' : 'C',
    'opls_465' : 'C_2',
    'opls_271' : 'C_3',
    'opls_277' : 'C_2',
    'opls_141' : 'CM',
    'opls_964' : 'CT',   # sp3
    'opls_415' : 'CT',
    'opls_161' : 'CT',
    'opls_755' : 'CT',
    'opls_135' : 'CT',
    # H
    'opls_255' : 'HC',
    'opls_279' : 'HC',
    'opls_144' : 'HC',
    'opls_146' : 'HA',
    'opls_759' : 'HC',
    'opls_140' : 'HC',
    'opls_240' : 'H',
    'opls_290' : 'H3',
    'opls_155' : 'HO',
    # O 
    'opls_441' : 'O2',
    'opls_236' : 'O',
    'opls_761' : 'ON',
    'opls_566' : 'OS',
    'opls_497' : 'OY',
    'opls_475' : 'OY',
    'opls_467' : 'OS',  
    'opls_269' : 'O_2',
    'opls_278' : 'O_2',
    'opls_268' : 'OH',
    'opls_167' : 'OH',
    'opls_154' : 'OH',
    'opls_179' : 'OS',
    'opls_272' : 'O2',
    # N
    'opls_603' : 'NC',
    'opls_262' : 'NZ',
    'opls_424' : 'NZ',
    'opls_237' : 'N',
    'opls_287' : 'N3',
    'opls_760' : 'NO',
    'opls_900' : 'NT',
    # P
    'opls_445' : 'P',
    # S
    'opls_474' : 'SY',
    'opls_493' : 'SY2',
    'opls_496' : 'SZ',
    'opls_202' : 'S',
    'opls_734' : 'SH',
    'opls_200' : 'SH',
    'opls_203' : 'S',

}
# 读取键参数文件
# Load bond parameters file
FFBondDict = json.load(open("Bondparas.json","r"))
# 提取键参数列表
# Extract bond parameters list
Bondparas = FFBondDict["bondsPara"]
Angelparas = FFBondDict["anglesPara"]
Dihedralsparas = FFBondDict["dihedralsPara"]
# 创建键参数查找表
# Create bond parameters lookup table
Bondparas_Lookup = {}
for item in Bondparas:
    key_pair = (item[0],item[1])
    normalized_key = tuple(sorted(key_pair))
    Bondparas_Lookup[normalized_key] = item[2]
# 创建角参数查找表
# Create angle parameters lookup table
Angleparas_Lookup = {}
for item in Angelparas:
    t1,t2,t3 = item[0],item[1],item[2]
    key = (min(t1,t3),t2,max(t1,t3))
    if key not in Angleparas_Lookup:
        Angleparas_Lookup[key] = item[3]
# 创建二面角参数查找表
# Create dihedral parameters lookup table
Dihedralsparas_Lookup = defaultdict(list)
for item in Dihedralsparas:
    t1,t2,t3,t4 = item[0],item[1],item[2],item[3]
    key = min((t1,t2,t3,t4),(t4,t3,t2,t1))
    Dihedralsparas_Lookup[key].append(item[4])

class BondType:
    """
    读取原子的连接信息返回键参数
    Read the connectivity information of atoms and return bond parameters
    """
    def __init__(self,atomtypes):
        self.atomtypes = atomtypes
        #print(self.atomtypes)
        self.bondtypes = self.at2bt()
        #print(self.bondtypes)
        self.bonds = []

    def at2bt(self):
        _bt = []
        for _at_i in self.atomtypes:
            _bt.append(BondTypeDict[_at_i])
        return _bt
    

def match_angle_param(angle_triples:list,Angleparas:list):
    _all_angle_params = []
    for _tri in angle_triples:
        key4lookup = tuple(sorted((_tri[0]['bondtype'],_tri[1]['bondtype'],_tri[2]['bondtype'])))
        print(key4lookup)

    



def get_bonds(mol2_graph):
    _BondParas = []
    _BondPairs = []
    # 遍历分子图的所有边并根据键类型查找键参数
    for edge in mol2_graph.edges(data=True):
        key4lookup = tuple(sorted((mol2_graph.nodes[edge[0]]['bondtype'],mol2_graph.nodes[edge[1]]['bondtype'])))
        _BondParas.append(Bondparas_Lookup.get(key4lookup, "Unknown Bond Type"))
        if _BondParas[-1] == "Unknown Bond Type":
            print(f"Warning: Unknown bond type for edge between atom {edge[0]} and atom {edge[1]} with bond types {key4lookup}")
        _BondPairs.append([mol2_graph.nodes[edge[0]]['atom_id'], mol2_graph.nodes[edge[1]]['atom_id'],_BondParas[-1]])
    return _BondPairs

def get_angles(mol2_graph):  # nx.Graph -> list[i,j,k,angle_param]
    # 提取分子图中的角度三元组
    _angle_triples = []
    for center_node in mol2_graph.nodes():
        neighbors = sorted(list(mol2_graph.neighbors(center_node))) # 获取中心节点的邻居节点并排序
        _n = len(neighbors)
        for i in range(_n):
            for k in range(i + 1, _n):
                angle_triple = (mol2_graph.nodes[neighbors[i]],
                                mol2_graph.nodes[center_node],
                                mol2_graph.nodes[neighbors[k]])
                _angle_triples.append(angle_triple)
    # 根据角三元组的键类型查找角度参数
    _AngleParas = []
    for _triple in _angle_triples:
        _a,_b,_c = _triple[0]['bondtype'], _triple[1]['bondtype'], _triple[2]['bondtype']
        key4lookup = (min(_a,_c), _b, max(_a,_c))
        _AngleParas.append(Angleparas_Lookup.get(key4lookup, "Unknown Angle Type"))
        if _AngleParas[-1] == "Unknown Angle Type":
            print(f"Warning: Unknown angle type by atom  {_triple[0]['atom_id']}, {_triple[1]['atom_id']}, {_triple[2]['atom_id']} ({_a}, {_b}, {_c})")
    # 合并三元组的原子ID和对应的角度参数
    _outAngleParas = []
    for i, _triple in enumerate(_angle_triples):
        _outAngleParas.append([_triple[0]['atom_id'], _triple[1]['atom_id'], _triple[2]['atom_id'], _AngleParas[i]])
    return _outAngleParas


def get_dihedrals(mol2_graph):
    """
    优化版的二面角参数获取函数
    时间复杂度从O(n^4)降低到O(E * max_degree^2)
    """
    _dihedral_quads = []
    visited_pairs = set()  # 用于避免重复的二面角
    # 遍历所有键（边）作为二面角的中间两个原子
    for j, k in mol2_graph.edges():
        # 获取j的邻居（除了k）
        neighbors_j = [n for n in mol2_graph.neighbors(j) if n != k]
        # 获取k的邻居（除了j）
        neighbors_k = [n for n in mol2_graph.neighbors(k) if n != j]
        
        # 生成所有可能的四元组 (i, j, k, l)
        for i in neighbors_j:
            for l in neighbors_k:
                # 避免形成三原子环（i == l）
                if i == l:
                    continue
                
                # 创建有序标识符以避免重复
                # 使用原子ID排序确保每个二面角只被记录一次
                quad_ids = tuple(sorted([i, j, k, l]))
                if quad_ids in visited_pairs:
                    continue
                
                # 标记为已访问
                visited_pairs.add(quad_ids)
                
                # 添加二面角四元组（保持原始顺序）
                dihedral_quad = (
                    mol2_graph.nodes[i],
                    mol2_graph.nodes[j],
                    mol2_graph.nodes[k],
                    mol2_graph.nodes[l]
                )
                _dihedral_quads.append(dihedral_quad)
    _DihedralParas = []
    for _quad in _dihedral_quads:
        t1 = _quad[0]['bondtype']
        t2 = _quad[1]['bondtype']
        t3 = _quad[2]['bondtype']
        t4 = _quad[3]['bondtype']
        key4lookup = min((t1,t2,t3,t4),(t4,t3,t2,t1))
        key_bak = min((t1,t2,t3,t4),(t4,t3,t2,t1))
        
        params = Dihedralsparas_Lookup.get(key4lookup, ["Unknown Dihedral Type"])
        # 尝试通配符匹配
        if params == ["Unknown Dihedral Type"]:
            key4lookup = min(('X',t2,t3,t4),(t4,t3,t2,'X'))
            params = Dihedralsparas_Lookup.get(key4lookup, ["Unknown Dihedral Type"])
        if params == ["Unknown Dihedral Type"]:
            key4lookup = min((t1,t2,t3,'X'),('X',t3,t2,t1))
            params = Dihedralsparas_Lookup.get(key4lookup, ["Unknown Dihedral Type"])
        if params == ["Unknown Dihedral Type"]:    
            key4lookup = min(('X',t2,t3,'X'),('X',t3,t2,'X'))
            params = Dihedralsparas_Lookup.get(key4lookup, ["Unknown Dihedral Type"])
        # 如果找到了参数但原始键不在查找表中，则缓存结果
        if params != ["Unknown Dihedral Type"] and key_bak not in Dihedralsparas_Lookup:
            Dihedralsparas_Lookup[key_bak] = params
        _DihedralParas.append(params)
        
        if params == ["Unknown Dihedral Type"]:
            print(f"Warning: Unknown dihedral type by atom {_quad[0]['atom_id']}, {_quad[1]['atom_id']}, {_quad[2]['atom_id']}, {_quad[3]['atom_id']} ({t1}, {t2}, {t3}, {t4})")
    
    _outDihedralParas = []
    for i, _quad in enumerate(_dihedral_quads):
        _outDihedralParas.append([_quad[0]['atom_id'],  _quad[1]['atom_id'], _quad[2]['atom_id'], _quad[3]['atom_id'], _DihedralParas[i]])
    
    return _outDihedralParas

def get_Pairs(mol2_graph):
    _PairParas = []
    visited_pairs = set()  # 用于避免重复的二面角
    # 遍历所有键（边）作为二面角的中间两个原子
    for j, k in mol2_graph.edges():
        # 获取j的邻居（除了k）
        neighbors_j = [n for n in mol2_graph.neighbors(j) if n != k]
        # 获取k的邻居（除了j）
        neighbors_k = [n for n in mol2_graph.neighbors(k) if n != j]
        
        # 生成所有可能的四元组 (i, j, k, l)
        for i in neighbors_j:
            for l in neighbors_k:
                # 避免形成三原子环（i == l）
                if i == l:
                    continue
                quad_ids = tuple(sorted([i, j, k, l]))
                if quad_ids in visited_pairs:
                    continue
                
                # 标记为已访问
                visited_pairs.add(quad_ids)
                pair = (mol2_graph.nodes[i]['atom_id'], mol2_graph.nodes[l]['atom_id'])
                _PairParas.append(pair)
    return _PairParas

if __name__ == "__main__":
    # 读取mol2文件
    mol2_graph = gp.parse_mol2_file("../PI-20.mol2")
    # 获取原子环境
    NeighborTree = gp.get_neighbors_tree(mol2_graph)  
    # 转换为原子类型的邻居树
    signatures =  gp.neighbor_tree_to_signature(NeighborTree, mol2_graph)
    # 识别原子类型
    from AtomType import AtomType
    AT = AtomType(signatures)  
    BT = BondType(AT.get_atom_types_list())
    # 将原子的键类型写入分子图的节点信息中
    for i, node in enumerate(mol2_graph.nodes(data=True)):
        node[1]['bondtype'] = BT.bondtypes[i]
    #print(get_bonds(mol2_graph))
    #match_angle_param(get_angles(mol2_graph),Angelparas)
    #print(get_angles(mol2_graph))
    #print(get_dihedrals(mol2_graph))
    #print(get_Pairs(mol2_graph))