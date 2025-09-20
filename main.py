import Graph as gp

if __name__ == "__main__":
    mol2_file = "../PI-20.mol2"  
    mol2_graph = gp.parse_mol2_file("../PI-20.mol2")
    # 获取邻居树
    NeighborTree = gp.get_neighbors_tree(mol2_graph)  # 获取邻居树
    # 转换为原子类型树
    AtTypeTree = gp.neighbors_tree_to_atom_types(NeighborTree, mol2_graph)  
    # 获取原子类型字典
    atom_types = gp.get_atom_type_dict(mol2_graph) 