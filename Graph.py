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

def get_neighbors_table(graph:nx.Graph) -> dict:
    """
    获取图中每个节点的一阶及二阶邻居
    
    参数:
        mol_graph (networkx.Graph): 输入的分子图对象
        
    返回:
        dict: 每个节点及其邻居节点的字典
    """
    neighbors_dict = {}      # 一阶邻居
    second_neighbors_dict = {}  # 二阶邻居

    for node in graph.nodes():
        # 获取一阶邻居
        first_neighbors = list(graph.neighbors(node))
        neighbors_dict[node] = first_neighbors
        # 获取二阶邻居
        second_neighbors = set()
        for neighbor in first_neighbors:
            second_neighbors.update(graph.neighbors(neighbor))

        # 移除自身和一阶邻居
        second_neighbors.discard(node)
        second_neighbors.difference_update(first_neighbors)
        second_neighbors_dict[node] = list(second_neighbors)

    return neighbors_dict, second_neighbors_dict

# 使用示例
if __name__ == "__main__":
    # 读取mol2文件
    mol2_graph = parse_mol2_file("../PI-20.mol2")
    
    if mol2_graph:
        print(f"图中有 {mol2_graph.number_of_nodes()} 个节点和 {mol2_graph.number_of_edges()} 条边")
        
        # 打印前5个节点的信息
        print("\n节点信息:")
        for i, node in enumerate(list(mol2_graph.nodes(data=True))[:5]):
            print(f"节点 {i+1}: {node}")
        
        # 打印前5条边的信息
        print("\n边信息:")
        for i, edge in enumerate(list(mol2_graph.edges(data=True))[:5]):
            print(f"边 {i+1}: {edge}")


