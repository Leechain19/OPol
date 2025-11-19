import Graph as gp
from AtomType import AtomType
from Charge import AtomCharge
from Formatoutput import Output4GRO

if __name__ == "__main__":
    mol2_graph = gp.parse_mol2_file("../TemplateConfigure/MOL2/acetone.mol2")
    # 获取原子环境
    NeighborTree = gp.get_neighbors_tree(mol2_graph)  
    # 转换为原子类型的邻居树
    signatures =  gp.neighbor_tree_to_signature(NeighborTree, mol2_graph)
    # 获取原子类型和电荷
    AT = AtomType(signatures)
    atom_types_list = AT.get_atom_types_list()
    atom_elements = AT.get_element_list()
    # 获取原子电荷
    AC = AtomCharge(signatures)
    charge_float = AC.get_rescaled_charges()
    # 获取原子的键类型
    from BondType import BondType
    BT = BondType(atom_types_list)
    # 将原子的键类型写入分子图的节点信息中
    for i, node in enumerate(mol2_graph.nodes(data=True)):
        node[1]['bondtype'] = BT.bondtypes[i]
    # 获取键长、键角、二面角信息
    import BondType as bp
    bonds = bp.get_bonds(mol2_graph)
    angles = bp.get_angles(mol2_graph)
    dihedrals = bp.get_dihedrals(mol2_graph)
    # 输出GRO文件格式
    groout = Output4GRO(mol2_graph, atom_types_list, atom_elements,charge_float,bonds,angles,dihedrals)
    # 写入文件
    fout  = open("acetone.itp", "w")
    fout.write(groout.Head())
    fout.write(groout.Atoms())
    fout.write("\n")
    fout.write(groout.Bonds())
    fout.write("\n")
    fout.write(groout.Angles())
    fout.write("\n")
    fout.write(groout.Dihedrals())
    fout.close()   
