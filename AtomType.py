import Graph as gp
import re

class AtomType:
    """
    表示一个原子的类型信息，包括其杂化状态和与邻居的成键模式。
    
    初始化方式：
        获取化学环境签名字符串: "C.ar|C.ar,C.ar,H,X|C.ar,C.ar,X,X;C.ar,C.2,X,X;X,X,X,X;X,X,X,X"
        通过OPLS的原子分类规则指定原子类型确定范德华参数(原子名)
    """

    def __init__(self, signature:dict):
        """
        初始化 AtomType 实例。

        参数:
            environment_signature (str): 化学环境签名列表, 其内部元素为signature字符串
            signature (str): 化学环境签名，格式如 "C.3|1:H,1:H,1:C.3"
            graph (nx.Graph): 分子图（用于从图直接构建）
            atom_id (int): 原子ID(配合 graph 使用）
        """        
        self.atom_sgnt = signature  # 原子化学环境签名
        self.atom_elements = []     # 原子元素符号列表
        self.atom_types = []        # 原子类型列表
        if not self.elementCheck():
            raise ValueError("This toolkit only supports H, C, N, O, P, S elements for now.")
        #print(self.atom_elements)
        self.get_atom_types()
        #print(self.atom_types)

    def elementCheck(self):
        """
        检查原子类型中的元素符号是否有效。
        
        返回:
            bool: 如果所有元素符号均有效则返回 True, w否则返回 False。
        """
        valid_elements = {"H", "C", "N", "O", "P", "S"}
        for atomid,sgnt in self.atom_sgnt.items():
            # 使用正则表达式匹配第一个 '.' 或 '|' 前的部分
            #print(sgnt)
            match = re.match(r'^([A-Za-z]+)[.|]', sgnt.strip("'"))
            core_atom = match.group(1) if match else None  # 提取核心原子符号
            #print(core_atom)
            if core_atom not in valid_elements:
                print(f"Invalid element symbol found: {core_atom} in atom ID {atomid}")
                return False
            self.atom_elements.append(core_atom)
        return True


    def get_atom_types(self):
        """
        获取原子类型列表。

        返回:
            list: 原子类型列表。
        """
        #print("Assigning atom types...")
        for atomid,sgnt in self.atom_sgnt.items():
            parts = sgnt.split('|')
            core_atom = parts[0]  
            Neigbor_Matrix = []
            Neigbor_Matrix.append(parts[1].split(','))  #添加一阶邻居
            #print(Neigbor_Matrix)
            Second_Neighbors = parts[2].split(';')
            Neigbor_Matrix.extend([nbr.split(',') for nbr in Second_Neighbors])  #添加二阶邻居
            #print(Neigbor_Matrix)
            # 开始根据核心原子和邻居信息确定原子类型
            #print(self.atom_types)
            if core_atom.startswith('C.'):
                self.atom_types.append(self.identify_carbon_type(core_atom, Neigbor_Matrix))
            elif core_atom.startswith('H'):
                self.atom_types.append(self.identify_hydrogen_type(core_atom, Neigbor_Matrix))
            elif core_atom.startswith('O.'):
                self.atom_types.append(self.identify_oxygen_type(core_atom, Neigbor_Matrix))
            elif core_atom.startswith('N.'):
                self.atom_types.append(self.identify_nitrogen_type(core_atom, Neigbor_Matrix))
            elif core_atom.startswith('P'):
                self.atom_types.append('opls_445')  # 磷原子
            elif core_atom.startswith('S.'):
                self.atom_types.append(self.identify_sulfur_type(core_atom, Neigbor_Matrix))
            else:
                raise ValueError(f"Unrecognized atom type: {core_atom}")
            #print(self.atom_types[-1])
        # 最后的原子类型检查
        for _atom in self.atom_types:
            #print(_atom)
            if type(_atom) != str:
                return ValueError("Unrecognized atomic types exist!")
            elif not _atom.startswith('opls_') :
                return ValueError("Unrecognized atomic types exist!")
        #print("Atom type assignment completed.")

    # 识别碳原子的原子类型            
    def identify_carbon_type(self, core_atom, Neigbor_Matrix):
        if core_atom == 'C.ar':
            if sum('.ar' in item for item in Neigbor_Matrix[0]) == 3:
                return 'opls_145B' #稠环碳
            else:
                return 'opls_145' # 芳香碳
        elif core_atom == 'C.1':
            # 邻居中有N.1，第二邻居为C
            if 'N.1' in Neigbor_Matrix[0] and sum('C.' in item for item in Neigbor_Matrix[0]) ==1 :
                return 'opls_754'  # 碳-碳-氮三键碳
            elif 'C.1' in Neigbor_Matrix[0] and 'H' in Neigbor_Matrix[0]: # 核心原子与C.1和H相连
                return 'opls_925'  # 末端炔烃碳
            # 一个一阶邻居为C.1另一个为并不包含H的C
            elif 'C.1' in Neigbor_Matrix[0] and sum('H' in item for item in Neigbor_Matrix[self.back_not_C1C_index(Neigbor_Matrix[0])+1]) == 0 :
                return 'opls_929'  # 无含氢邻居炔烃
            # 一个一阶邻居为C.1另一个为仅包含一个H的C
            elif 'C.1' in Neigbor_Matrix[0] and sum('H' in item for item in Neigbor_Matrix[self.back_not_C1C_index(Neigbor_Matrix[0])+1]) == 1:
                return 'opls_928'  # 末端炔烃碳
            else:
                return 'opls_927'  # 普通炔烃碳
        elif core_atom == 'C.2':
            # 一阶邻居是N.2或N.pl3
            if 'N.2' in Neigbor_Matrix[0] or 'N.pl3' in Neigbor_Matrix[0]:
                return 'opls_302'  # 胍(C=N)
            # 含有两个氧的sp2碳，羧酸、羧酸根、酯
            elif sum('O.' in item for item in Neigbor_Matrix[0]) == 2 :
                if 'O.3' in Neigbor_Matrix[0] : # 有O.3氧
                    if 'H' in Neigbor_Matrix[Neigbor_Matrix[0].index('O.3')+1] : 
                        return 'opls_267' # 羧酸 COOH
                    else:
                        return 'opls_465' # COOR
                else:
                    return 'opls_271' # 羧酸根 COO-
            # 如果碳氮氧CNO各一个，氨基酸酰胺C
            elif 'O.2' in Neigbor_Matrix[0] and 'C.3' in Neigbor_Matrix[0] and 'N.am' in Neigbor_Matrix[0] :
                return 'opls_235'
            # 尿素碳，邻居两N一O
            elif 'O.2' in Neigbor_Matrix[0] and sum('N.am' in item for item in Neigbor_Matrix[0]) == 2:
                return 'opls_247'
            elif 'O.2' in Neigbor_Matrix[0]:
                return 'opls_277' # 醛/酮
            else:
                return 'opls_141' # 普通烯烃C.2
        elif core_atom == 'C.3':
            # 邻居4个均为F
            if sum('F' in item for item in Neigbor_Matrix[0]) == 4:
                return 'opls_964'  # 四氟化碳
            # 邻居为S.2/O.2/N.2/C.2且另外3个为H
            elif any(nbr in ['S.2', 'O.2', 'N.2', 'C.2'] for nbr in Neigbor_Matrix[0]) and Neigbor_Matrix[0].count('H') == 3:
                return 'opls_415'  # 甲基酯
            # 邻居有3个F，且第四个原子为O.2/C.ar
            elif Neigbor_Matrix[0].count('F') == 3 and any(nbr in ['O.2', 'C.ar'] for nbr in Neigbor_Matrix[0]):
                return 'opls_161'  # 三氟氧代碳
            elif 'C.1' in Neigbor_Matrix[0]:
                return 'opls_755'  # 与炔烃碳相连的碳
            else:
                return 'opls_135'  # 普通sp3碳
        else:
            return ValueError("Unrecognized carbon atom type.")

    def identify_hydrogen_type(self, core_atom, Neigbor_Matrix):
        if 'C.2' in Neigbor_Matrix[0]:
            if 'N.am' in Neigbor_Matrix[1] :
                return 'opls_255'  # 酰胺碳氢
            elif 'O.2' in Neigbor_Matrix[1] or 'O.co2' in Neigbor_Matrix[1]:
                return 'opls_279' # 羰基碳氢
            else:
                return 'opls_144'  # 烯烃碳氢
        elif 'C.ar' in Neigbor_Matrix[0]:
            return 'opls_146'  # 芳香碳氢
        elif 'C.3' in Neigbor_Matrix[0]:
            if 'O.3' in Neigbor_Matrix[1] or 'C.2' in Neigbor_Matrix[1] or 'N.am' in Neigbor_Matrix[1]:
                return 'opls_279'  # 甲氧基碳氢或乙烯基碳氢
            elif 'C.1' in Neigbor_Matrix[1] or 'N.3' in Neigbor_Matrix[1] :
                return 'opls_759'  # 与炔烃碳或腈基相连的碳氢
            else:
                return 'opls_140'  # 烷烃碳氢
        elif 'N.am' in Neigbor_Matrix[0] or 'N.pl3' in Neigbor_Matrix[0] :
            return 'opls_240'  # 酰胺N氢
        elif 'N.3' in Neigbor_Matrix[0] :
            return 'opls_290'    # 常规氮H
        elif 'O.3' in Neigbor_Matrix[0] or 'S.3' in Neigbor_Matrix[0] or 'C.1' in Neigbor_Matrix[0] :
            return 'opls_155'  # 杂原子相连的碳氢
        else:
            return ValueError("Unrecognized hydrogen atom type.")

    def identify_oxygen_type(self, core_atom, Neigbor_Matrix):
        if core_atom == 'O.2':
            #print(Neigbor_Matrix[0])
            if 'P.3' in Neigbor_Matrix[0]:
                return 'opls_441'  # 磷酸酯氧
            elif 'N.am' in Neigbor_Matrix[1]:
                return 'opls_236'  # 酰胺氧
            elif 'N.3' in Neigbor_Matrix[0] and 'O.2' in Neigbor_Matrix[1]:
                return 'opls_761'  # 硝基 
            elif 'N.pl3' in Neigbor_Matrix[0] and 'O.2' in Neigbor_Matrix[1]:
                return 'opls_761'  # 硝基
            elif 'N.pl3' in Neigbor_Matrix[0] and 'O.co2' in Neigbor_Matrix[1]:
                return 'opls_761'  # 硝基 
            elif '.ar' in Neigbor_Matrix[0][0]:
                return 'opls_566'  # 芳环氧
            elif 'S.o' in Neigbor_Matrix[0] or 'S.O' in Neigbor_Matrix[0] or 'S.o2' in Neigbor_Matrix[0]:
                if sum('O.2' in item for item in Neigbor_Matrix[1]) == 0:
                    return 'opls_497'  # 亚砜
                else :
                    return 'opls_475'  # 砜 磺酰氧
            elif 'C.2' in Neigbor_Matrix[0] and 'O.3' in Neigbor_Matrix[1]:
                return 'opls_269'
            elif 'C.2' in Neigbor_Matrix[0]:
                return 'opls_278'  # 醛 酮 酯
            else:
                return ValueError("Unrecognized oxygen atom type.")
        
        elif core_atom == 'O.3':
            if 'C.2' in Neigbor_Matrix[0] and 'H' in Neigbor_Matrix[0]:
                return 'opls_268'  # C.2-OH
            elif 'C.2' in Neigbor_Matrix[0]:
                return 'opls_467'  # 酯氧
            elif 'C.ar' in Neigbor_Matrix[0] and 'H' in Neigbor_Matrix[0]:
                return 'opls_167'  # 酚氧
            elif 'H' in Neigbor_Matrix[0]:
                return 'opls_154'  # 普通醇
            elif 'C.3' in Neigbor_Matrix[0] or 'C.ar' in Neigbor_Matrix[0]:
                return 'opls_179'  # 醚氧
            else:
                return ValueError("Unrecognized oxygen atom type.")
        elif core_atom == 'O.co2':
            if 'N.pl3' in Neigbor_Matrix[0]:
                return 'opls_761'  # 硝基氧
            else:
                return 'opls_272'
        else:
            #print(core_atom)
            return ValueError("Unrecognized oxygen atom type.")

    def identify_nitrogen_type(self, core_atom, Neigbor_Matrix):
        if core_atom == 'N.ar':
            return 'opls_603'      # 芳环氮
        elif core_atom == 'N.1':
            if 'C.1' in Neigbor_Matrix[0]:
                return 'opls_262'  # 普通C%N
            else :
                return 'opls_424'  # 离子化C%N
        elif core_atom == 'N.pl3' and sum('O.' in item for item in Neigbor_Matrix[0]) == 2:
            return 'opls_760'      # 硝基氮
        elif core_atom == 'N.am' :
            return 'opls_237'      # 酰胺N
        elif core_atom == 'N.2':
            return 'opls_287'      # N+ 
        elif core_atom == 'N.3':
            # 邻居中有两个O.2，第三邻居为C.3/C.ar
            if Neigbor_Matrix[0].count('O.2') == 2 :
                return 'opls_760'  # 硝基氮
            else :
                return 'opls_900'  # 普通胺氮
        else:
            return 'opls_900'  # 普通胺氮

    def identify_sulfur_type(self, core_atom, Neigbor_Matrix):  
        if core_atom == 'S.o' or core_atom == 'S.o2' or core_atom == 'S.O':
            if sum('O.2' in item for item in Neigbor_Matrix[0]) == 2 and 'N.pl3' in Neigbor_Matrix[0]:
                return 'opls_474'   # 磺胺
            elif sum('O.2' in item for item in Neigbor_Matrix[0]) == 2 :
                return 'opls_493'  # 砜 S(=O)2R2
            else :
                return 'opls_496' # 亚砜 S(=O)R2

        elif core_atom == 'S.2' :
            return 'opls_202' # S=C
        elif core_atom == 'S.3':
            if 'H' in Neigbor_Matrix[0] and 'C.ar' in Neigbor_Matrix[0]:
                return 'opls_734'  # 硫酚
            elif 'H' in Neigbor_Matrix[0] :
                return 'opls_200'  # 硫醇 
            else :
                return 'opls_203'  # 二硫化物 硫醚等普通sp3硫



    def get_atom_types_list(self):
        """
        获取原子类型列表。

        返回:
            list: 原子类型列表。
        """
        return self.atom_types

    def get_element_list(self):
        """
        获取原子元素符号列表。

        返回:
            list: 原子元素符号列表。
        """
        return self.atom_elements

    def back_not_C1C_index(self,lst):
        for i, item in enumerate(lst):
            if item.startswith('C.') and item != 'C.1':
                return i 
        return None


if __name__ == "__main__":
    # 读取mol2文件
    mol2_graph = gp.parse_mol2_file("../TemplateConfigure/MOL2/sulfonamide.mol2")
    # 获取原子环境
    NeighborTree = gp.get_neighbors_tree(mol2_graph)  
    # 转换为原子类型的邻居树
    signatures =  gp.neighbor_tree_to_signature(NeighborTree, mol2_graph)
    # 创建 AtomType 实例
    AT = AtomType(signatures)
    print(AT.get_atom_types_list())
