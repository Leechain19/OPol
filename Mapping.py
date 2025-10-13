import Graph as gp
import yaml








if __name__ == "__main__":
    # 读取mol2文件
    mol2_graph = gp.parse_mol2_file("../PI-20.mol2")
    # 获取邻居树
    NeighborTree = gp.get_neighbors_tree(mol2_graph)  
    # 转换为原子类型的邻居树
    signatures =  gp.neighbor_tree_to_signature(NeighborTree, mol2_graph)
    # 输出第31个原子的环境签名
    print(signatures[1])