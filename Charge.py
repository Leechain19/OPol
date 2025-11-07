import Graph as gp
import json

class AtomCharge:
    def __init__(self, signature:dict):
        self.atom_sgnt = signature  # 原子化学环境签名
        self.untreated_charges = self.Allocate_initial_charge() # 初始电荷分配
        #print(self.untreated_charges)
        self.charge_rescaled = self.charge_rescale()  # 电荷重标定


    def Allocate_initial_charge(self):
        atom_charges = []
        with open('AtomChargeDict.json', 'r', encoding='utf-8') as file:
            data = json.load(file)
        #print(data['C.2|C.3,O.2,O.3,X|H,H,H,X;X,X,X,X;H,X,X,X;X,X,X,X'])
        for atom_id, sgnt in self.atom_sgnt.items():
            try:
                #print(data[sgnt])
                atom_charges.append(data[sgnt])
            except :
                # 如果签名未找到，则根据签名的相似度分配电荷
                #print(f"分配电荷中，签名未找到: {sgnt} 对应原子ID: {atom_id}")
                assigned_charge = self.assign_charge_by_similarity(data, sgnt)
                #print(f"分配的电荷为: {assigned_charge} 对应原子ID: {atom_id}")
                atom_charges.append(assigned_charge)
        return atom_charges

            
        #print(atom_charges)
    # 根据签名的相似度分配电荷
    def assign_charge_by_similarity(self, data, sgnt):
        max_similarity = 0
        assigned_charge = 0.0
        for known_sgnt, charge in data.items():
            similarity = self.calculate_similarity(sgnt, known_sgnt)
            if similarity > max_similarity:
                max_similarity = similarity
                assigned_charge = charge
        return assigned_charge

    def calculate_similarity(self, sgnt1, sgnt2):
        # 相似度计算方法：在确保中心原子相同的情况下，计算两个签名中相同字符的数量
        set1 = set(sgnt1.split('|'))
        set2 = set(sgnt2.split('|'))
        if sgnt1.split('|')[0] != sgnt2.split('|')[0]:
            return 0  # 中心原子不同，相似度为0
        else:
            common_elements = set1.intersection(set2)
            return len(common_elements)

    def charge_rescale(self):
        total_charge = sum(self.untreated_charges)
        if total_charge == 0:
            print("Total charge is already zero. No rescaling needed.")
            return self.untreated_charges
        else:
            print(f"Total charge before rescaling: {total_charge}")
            # 分别计算正负电荷的总和
            _postive_charge, _negative_charge = 0.0, 0.0
            for _charge in self.untreated_charges:
                if _charge >= 0:
                    _postive_charge += _charge
                else:
                    _negative_charge += _charge
            correction_factor_p = 1 - ((_postive_charge + _negative_charge) * _postive_charge) / (_postive_charge**2 + _negative_charge**2)
            correction_factor_n = 1 - ((_postive_charge + _negative_charge) * _negative_charge) / (_postive_charge**2 + _negative_charge**2)
            # 分别对正负电荷进行修正
            rescaled_charges = []
            for _charge in self.untreated_charges:
                if _charge >= 0:
                    rescaled_charges.append(_charge * correction_factor_p)
                else:
                    rescaled_charges.append(_charge * correction_factor_n)
            total_rescaled_charge = sum(rescaled_charges)
            print(f"Total charge after rescaling: {total_rescaled_charge}")
            return rescaled_charges



if __name__ == "__main__":
    # 读取mol2文件
    mol2_graph = gp.parse_mol2_file("../PI-20.mol2")
    # 获取原子环境
    NeighborTree = gp.get_neighbors_tree(mol2_graph)  
    # 转换为原子类型的邻居树
    signatures =  gp.neighbor_tree_to_signature(NeighborTree, mol2_graph)
    # 创建 AtomType 实例
    AtomCharge(signatures)