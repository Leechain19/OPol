import Graph as gp



if __name__ == "__main__":
    mol2_file = "../PI-20.mol2"  
    mol_graph = gp.parse_mol2_file(mol2_file)
    fn,sn = gp.get_neighbors_table(mol_graph)
    print("First neighbors:", fn)    
    print("Second neighbors:", sn)
    print(mol_graph.nodes[500]['atom_type'])