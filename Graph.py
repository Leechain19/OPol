import networkx as nx
import re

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
    atom_pattern = re.compile(r'^\s*(\d+)\s+(\S+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(\S+)\s+(\d+)\s+\S+\s+(-?\d+\.\d+)')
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
                        charge = float(match.group(8))
                        
                        # 添加节点，节点ID使用原子编号
                        graph.add_node(atom_id, 
                                      atom_type=atom_type, 
                                      charge=charge, 
                                      atom_id=atom_id,
                                      atom_name=atom_name)
                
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

def neighbors_tree_to_atom_types(neighbor_tree: dict, graph: nx.Graph) -> dict:
    """
    将基于节点ID的邻居树转换为基于原子类型的邻居树

    参数:
        neighbor_tree (dict): 来自 get_neighbors_tree 的输出，格式为
                              {node: [[f1,f2,f3,f4], [s11,s12,s13,s14], ...]}
        graph (nx.Graph): 原始分子图，节点属性包含 'atom_type'

    返回:
        dict: 结构相同, 但所有节点ID替换为 atom_type 字符串，-1 保持不变
    """
    type_tree = {}

    for node, tree in neighbor_tree.items():
        new_tree = []

        for row in tree:
            new_row = []
            for nbr_id in row:
                if nbr_id == -1:
                    new_row.append(-1)
                else:
                    # 获取该邻居的 atom_type
                    atom_type = graph.nodes[nbr_id].get('atom_type', 'UNKNOWN')
                    new_row.append(atom_type)
            new_tree.append(new_row)

        type_tree[node] = new_tree

    return type_tree

def get_atom_type_dict(graph: nx.Graph) -> dict:
    """
    从分子图中提取原子ID到原子类型的映射字典。

    参数:
        graph (nx.Graph): 由 parse_mol2_file 等函数构建的分子图，
                          节点包含 'atom_type' 属性。

    返回:
        dict: 键为原子ID (int)，值为对应的原子类型 (str)。
              若节点无 atom_type 属性，则使用 'UNKNOWN' 作为默认值。

    示例:
        >>> atom_types = get_atom_type_dict(mol2_graph)
        >>> print(atom_types[1])  # 输出类似: 'C.3'
    """
    if graph is None:
        raise ValueError("输入图对象为 None，请检查 mol2 文件是否正确读取。")

    atom_type_dict = {}
    for node in graph.nodes:
        atom_type = graph.nodes[node].get('atom_type', 'UNKNOWN')
        atom_type_dict[node] = atom_type

    return atom_type_dict


# 使用示例
if __name__ == "__main__":
    # 读取mol2文件
    mol2_graph = parse_mol2_file("../PI-20.mol2")
    NeighborTree = get_neighbors_tree(mol2_graph)  # 获取邻居树
    AtTypeTree = neighbors_tree_to_atom_types(NeighborTree, mol2_graph)  # 转换为原子类型树
    #print(AtTypeTree[31])
    atom_types = get_atom_type_dict(mol2_graph)
    print(atom_types[1])  # 输出第一个原子的类型
    print(atom_types[31]) # 输出第31个原子的类型


