import Graph as gp
from AtomType import AtomType
from Charge import AtomCharge
from Formatoutput import Output4GRO
import os
import sys
import argparse




def main():
    parser = argparse.ArgumentParser(description="Convert MOL2 file to GROMACS ITP format")
    parser.add_argument("mol2_file", help="Path to the input MOL2 file")
    parser.add_argument("-o", "--output", help="Path to the output ITP file. "
                                               "If not provided, defaults to <input>.itp")
    argps = parser.parse_args()
    mol2_file = argps.mol2_file
    if mol2_file[-5:].lower() != ".mol2":
        print("Error: Input file must be a MOL2 file with .mol2 extension.")
        return NameError("Input file must be a MOL2 file with .mol2 extension.")
    if argps.output:
        itp_file = argps.output
    else:
        base_name = os.path.splitext(mol2_file)[0]
        itp_file = base_name + ".itp" 

    # 读取MOL2文件并转换为分子图
    # Read MOL2 file and convert to molecular graph
    print("Coverting MOL2 file to Graph...")
    mol2_graph = gp.parse_mol2_file(mol2_file)
    # 获取原子环境
    # Get Neighbor Tree
    NeighborTree = gp.get_neighbors_tree(mol2_graph)  
    # 转换为原子类型的邻居树
    # Convert Neighbor Tree to Signatures
    signatures =  gp.neighbor_tree_to_signature(NeighborTree, mol2_graph)
    # 获取原子类型
    # Get Atom Types
    print("Assigning Atom Types...")
    AT = AtomType(signatures)
    atom_types_list = AT.get_atom_types_list()
    atom_elements = AT.get_element_list()
    # 获取原子电荷
    # Get Atom Charges
    print("Assigning Atom Charges...")
    AC = AtomCharge(signatures,atom_types_list)
    charge_float = AC.get_rescaled_charges()
    # 获取原子的键类型
    # Get Bond Types
    print("Assigning Bond Types...")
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
    pairs = bp.get_Pairs(mol2_graph)
    # 输出GRO文件格式
    # Output to GROMACS ITP format
    print("Writing ITP file...")
    groout = Output4GRO(mol2_graph, atom_types_list, atom_elements,charge_float,bonds,angles,dihedrals,pairs)
    # 写入文件
    # Write to file
    fout  = open(itp_file, "w")
    fout.write(groout.Head())
    fout.write(groout.Atoms())
    fout.write("\n")
    fout.write(groout.Bonds())
    fout.write("\n")
    fout.write(groout.Angles())
    fout.write("\n")
    fout.write(groout.Dihedrals())
    fout.write("\n")
    fout.write(groout.Pairs())
    fout.close()   
    print("Done.")


if __name__ == "__main__":
    import time
    start_time = time.time()
    main()
    end_time = time.time()
    fout = open("../Speed/time.log","a")
    print(f"{end_time - start_time:.2f}",file=fout)
    fout.close()