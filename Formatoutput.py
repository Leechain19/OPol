import Graph as gp
from Charge import AtomCharge





if __name__ == "__main__":
    mol2_graph = gp.parse_mol2_file("../PI-20.mol2")
    # 获取原子环境
    NeighborTree = gp.get_neighbors_tree(mol2_graph)  
    # 转换为原子类型的邻居树
    signatures =  gp.neighbor_tree_to_signature(NeighborTree, mol2_graph)
    # 创建 AtomType 实例
    At = AtomCharge(signatures)
    charge_float = At.get_rescaled_charges()
    print(charge_float)
    
   