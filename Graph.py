import networkx as nx
import re

###################################################################
#                                                                 #
#                 用于读取mol2文件并转换为图对象                    #
#                                                                 #
###################################################################
def parse_mol2_file(filename:str) -> nx.Graph:
    """
    读取mol2文件并转换为NetworkX图对象
    
    参数:
        filename (str): mol2文件的路径
        
    返回:
        networkx.Graph: 包含原子信息和键信息的图对象
    """
    # 创建空的无向图
    graph = nx.Graph()
    
    # 定义正则表达式匹配原子行和键行
    atom_pattern = re.compile(r'^\s*(\d+)\s+(\S+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(\S+)\s+(\d+)\s+(\S+)\s+(-?\d+\.\d+)')
    bond_pattern = re.compile(r'^\s*(\d+)\s+(\d+)\s+(\d+)\s+(\S+)')
    
    # 标记是否在ATOM或BOND部分
    in_atom_section = False
    in_bond_section = False
    
    try:
        with open(filename, 'r') as file:
            for line in file:
                # 检查是否进入ATOM部分
                if line.startswith('@<TRIPOS>ATOM'):
                    in_atom_section = True
                    in_bond_section = False
                    continue
                
                # 检查是否进入BOND部分
                elif line.startswith('@<TRIPOS>BOND'):
                    in_atom_section = False
                    in_bond_section = True
                    continue
                
                # 检查是否离开ATOM或BOND部分
                elif line.startswith('@<TRIPOS>'):
                    in_atom_section = False
                    in_bond_section = False
                    continue
                
                # 处理ATOM部分
                if in_atom_section and line.strip():
                    match = atom_pattern.match(line)
                    if match:
                        atom_id = int(match.group(1))
                        atom_name = match.group(2)
                        atom_type = match.group(6)
                        #charge = float(match.group(9))
                        resid = match.group(7)
                        resname = match.group(8)
                        
                        # 添加节点，节点ID使用原子编号
                        graph.add_node(atom_id, 
                                      atom_type=atom_type, 
                                      #charge=charge, 
                                      atom_id=atom_id,
                                      atom_name=atom_name,
                                      resid=resid,
                                      resname=resname)
                
                # 处理BOND部分
                elif in_bond_section and line.strip():
                    match = bond_pattern.match(line)
                    if match:
                        atom1_id = int(match.group(2))
                        atom2_id = int(match.group(3))
                        bond_type = match.group(4)
                        
                        # 添加边
                        graph.add_edge(atom1_id, atom2_id, bond_type=bond_type)
    
    except FileNotFoundError:
        print(f"错误: 找不到文件 {filename}")
        return None
    except Exception as e:
        print(f"读取文件时发生错误: {e}")
        return None
    
    return graph

def get_neighbors_tree(graph: nx.Graph, max_first=4, max_second=4) -> dict:
    """
    为每个原子生成固定大小的邻居数组，便于向量化处理。
    
    返回格式:
        dict[node] = [
            [f1, f2, f3, f4],         # 一阶邻居(最多4个, 不足补-1)
            [s11, s12, s13, s14],     # 第一个一阶邻居的二阶邻居
            [s21, s22, s23, s24],     # 第二个...
            [s31, s32, s33, s34],
            [s41, s42, s43, s44]
        ]
    
    参数:
        graph (nx.Graph): 分子图
        max_first (int): 最多保留的一阶邻居数量(建议4, OPLS原生不包含5个键的结构)
        max_second (int): 每个一阶邻居最多保留的二阶邻居数量(建议4)
        
    返回:
        dict: 键为原子ID,值为5x4的整数列表(-1表示空)
    """
    result = {}
    
    for node in graph.nodes:
        # 获取一阶邻居（排除自身）
        first_neighbors = sorted(graph.neighbors(node))  # 排序保证一致性
        first_neighbors = first_neighbors[:max_first]    # 截断至最多 max_first 个
        first_neighbors += [-1] * (max_first - len(first_neighbors))  # 填充到 max_first

        # 构建每一行的二阶邻居列表
        second_shell_rows = []
        for nbr in sorted(graph.neighbors(node))[:max_first]:  # 只取前 max_first 个
            # 获取 nbr 的所有邻居，排除中心 node
            second_neighbors = [snbr for snbr in graph.neighbors(nbr) if snbr != node]
            second_neighbors = sorted(second_neighbors)  # 排序
            second_neighbors = second_neighbors[:max_second]
            second_neighbors += [-1] * (max_second - len(second_neighbors))
            second_shell_rows.append(second_neighbors)

        # 如果实际一阶邻居少于 max_first，补空行
        while len(second_shell_rows) < max_first:
            second_shell_rows.append([-1] * max_second)

        # 组合成 5x4 数组：[first_neighbors] + second_shell_rows（共5行）
        # 注意：first_neighbors 是 4 个元素，每行 second_shell 也是 4 个
        neighbor_array = [first_neighbors] + second_shell_rows  # 总共 5 行

        result[node] = neighbor_array

    return result


def neighbor_tree_to_signature(neighbor_tree: dict, graph: nx.Graph) -> dict:
    """
    将 get_neighbors_tree 的输出转换为你指定的字符串格式：
        "中心原子类型|一阶邻居类型|二阶邻居矩阵"
    示例: 'O.3|C.3,C.3,O.3|H.1,C.3;H.1,H.1;H.1,C.3'

    参数:
        neighbor_tree (dict): get_neighbors_tree 的输出
        graph (nx.Graph): 分子图，含 atom_type 属性

    返回:
        dict: 键为原子ID，值为格式化字符串
    """
    signature_dict = {}

    for node, tree in neighbor_tree.items():
        # 中心原子类型
        center_type = graph.nodes[node].get('atom_type', 'UNKNOWN')

        # 第一行是一阶邻居 ID 列表
        first_ids = tree[0]
        first_types = []
        for nid in first_ids:
            if nid == -1:
                first_types.append('X')
            else:
                first_types.append(graph.nodes[nid].get('atom_type', 'UNKNOWN'))

        # 后四行是二阶邻居（每行对应一个一阶邻居）
        second_matrix = []
        for row in tree[1:]:  # tree[1:] 是四个二阶行
            second_types = []
            for nid in row:
                if nid == -1:
                    second_types.append('X')
                else:
                    second_types.append(graph.nodes[nid].get('atom_type', 'UNKNOWN'))
            second_matrix.append(','.join(second_types))

        # 拼接成最终字符串
        first_line = ','.join(first_types)
        second_line = ';'.join(second_matrix)
        signature = f"{center_type}|{first_line}|{second_line}"

        signature_dict[node] = signature

    return signature_dict


def get_atom_chemical_env(graph: nx.Graph) -> dict:
    """
    为分子图中每个原子生成化学环境签名，包含中心原子类型、每个键的类型及对应邻居原子类型。

    返回格式:
        dict[atom_id] = "中心原子类型|键类型:邻居原子类型,键类型:邻居原子类型,..."
        示例: 'O.3|1:C.3,1:C.3,2:O.2'

    参数:
        graph (nx.Graph): 分子图，节点含 atom_type 属性，边含 bond_type 属性

    返回:
        dict: 键为原子ID, 值为格式化字符串
    """
    chemical_env_dict = {}

    for node in graph.nodes:
        # 中心原子类型
        center_type = graph.nodes[node].get('atom_type', 'UNKNOWN')

        # 获取所有邻居及对应的键类型和邻居原子类型
        bond_info = []
        for neighbor in graph.neighbors(node):
            bond_type = graph.edges[node, neighbor].get('bond_type', 'UNKNOWN')
            neighbor_atom_type = graph.nodes[neighbor].get('atom_type', 'UNKNOWN')
            bond_info.append(f"{bond_type}:{neighbor_atom_type}")

        # 排序以保证一致性（按字符串排序）
        bond_info_sorted = sorted(bond_info)

        # 组合成字符串
        bond_str = ','.join(bond_info_sorted) if bond_info else 'NONE'

        # 构建最终签名
        signature = f"{center_type}|{bond_str}"
        chemical_env_dict[node] = signature

    return chemical_env_dict


# 使用示例
if __name__ == "__main__":
    # 读取mol2文件
    mol2_graph = parse_mol2_file("../PI-20.mol2")
    # 获取邻居树
    NeighborTree = get_neighbors_tree(mol2_graph)  
    # 转换为原子类型的邻居树
    signatures =  neighbor_tree_to_signature(NeighborTree, mol2_graph)
    # 输出第31个原子的环境签名
    print(signatures[31])
    # 获取原子环境
    envireonments = get_atom_chemical_env(mol2_graph)
    print(envireonments[31])

    for node in mol2_graph.nodes:
        print(f"Atom ID: {node}, Residue ID: {mol2_graph.nodes[node].get('resid', 'N/A')}, Resname : {mol2_graph.nodes[node].get('resname', 'N/A')}") 