import Graph as gp
import json
# 用于Mulliken电荷的重标定参数
ScaleDict = {
    'opls_135' : [ 0.41118346386545684 , -0.04728644192029271 ],
    'opls_145' : [ 0.4794258789325676 , -0.05012118322252923 ],
    'opls_140' : [ 0.4170335614181336 , 0.03258070552955016 ],
    'opls_146' : [ 0.5138988430244583 , 0.07450525804408638 ],
    'opls_141' : [ 0.3004610205671738 , -0.1367652807670259 ],
    'opls_279' : [ 0.2835965718708309 , 0.0599135700323685 ],
    'opls_144' : [ 0.1914182508126161 , 0.10611947272178776 ],
    'opls_145B' : [ 0.16388844081133203 , -0.020521472323895944 ],
    'opls_179' : [ 0.2440607722543982 , -0.285420771057 ],
    'opls_900' : [ 0.8653640638724014 , -0.5448667659186669 ],
    'opls_759' : [ 0.4625845060688178 , 0.023502073134598324 ],
    'opls_290' : [ 0.09903355485874911 , 0.3199254796490502 ],
    'opls_154' : [ 0.2527410651884079 , -0.568008358179812 ],
    'opls_155' : [ 1.8172522020348294 , -0.03463834882183132 ],
    'opls_755' : [ 0.19548388556797325 , 0.009585528726007713 ],
    'opls_927' : [ 0.7247474475219154 , -0.18220030403329276 ],
    'opls_925' : [ -0.06251080845946505 , -0.2907614494110885 ],
    'opls_415' : [ -0.09708213866515768 , -0.29844676903450457 ],
    'opls_277' : [ 0.04644588212005174 , 0.36561565079128866 ],
    'opls_278' : [ 0.3638921207563664 , -0.36014031531467194 ],
    'opls_760' : [ -0.8570193553980111 , 0.35447657462167703 ],
    'opls_761' : [ 0.1034599519825938 , -0.3080697308578935 ],
    'opls_167' : [ -0.6070351337660114 , -0.8540213710975816 ],
    'opls_240' : [ 1.3318414163512735 , 0.12481070541787043 ],
    'opls_603' : [ 0.24082470844177034 , -0.40600581716398926 ],
    'opls_202' : [ 0.0014265335235376967 , 0.07354550641940083 ],
    'opls_754' : [ 4.631891426903647 , 0.5321560300465453 ],
    'opls_262' : [ 0.26093871709175587 , -0.3522908089067616 ],
    'opls_235' : [ 0.011904881705536262 , 0.616480337573401 ],
    'opls_236' : [ -0.1170911290071423 , -0.4818187615390167 ],
    'opls_237' : [ 0.6197884697830961 , -1.0036604442916577 ],
    'opls_200' : [ 0.4714641277819368 , -0.33180363530918555 ],
    'opls_467' : [ 0.4020341360766891 , -0.17195 ],
    'opls_465' : [ 0.8221925133689835 , 0.24599999999999997 ],
    'opls_269' : [ 0.7019805092738131 , -0.2233 ],
    'opls_255' : [ 0.4729166666666664 , 0.06809999999999998 ]
}

class AtomCharge:
    def __init__(self, signature:dict, atom_types_list:list,target_total_charge:int=0):
        self.atom_sgnt = signature  # 原子化学环境签名
        self.atom_types_list = atom_types_list
        self.target_total_charge = target_total_charge
        self.untreated_charges = self.Allocate_initial_charge() # 初始电荷分配
        self.scaled_charges = self.charge_scale()  # 电荷缩放
        self.charge_rescaled = self.charge_rescale()  # 电荷重缩放归0校正
        

    def Allocate_initial_charge(self):
        atom_charges = []
        with open('AtomChargeDict.json', 'r', encoding='utf-8') as file:
            self.charge_dict = json.load(file)
        #print(data['C.2|C.3,O.2,O.3,X|H,H,H,X;X,X,X,X;H,X,X,X;X,X,X,X'])
        for atom_id, sgnt in self.atom_sgnt.items():
            try:
                #print(data[sgnt])
                atom_charges.append(self.charge_dict[sgnt])
            except :
                # 如果签名未找到，则根据签名的相似度分配电荷
                #print(f"分配电荷中，签名未找到: {sgnt} 对应原子ID: {atom_id}")
                assigned_charge = self.assign_charge_by_similarity(sgnt)
                #print(f"分配的电荷为: {assigned_charge} 对应原子ID: {atom_id}")
                atom_charges.append(assigned_charge)
        return atom_charges

            
        #print(atom_charges)
    # 根据签名的相似度分配电荷
    def assign_charge_by_similarity(self, sgnt):
        max_similarity = 0
        assigned_charge = 0.0
        for known_sgnt, charge in self.charge_dict.items():
            similarity = self.calculate_similarity(sgnt, known_sgnt)
            if similarity > max_similarity:
                max_similarity = similarity
                assigned_charge = charge
        self.charge_dict[sgnt] = assigned_charge  # 将新签名和分配的电荷添加到字典中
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
    
    #首先将Mulliken错误估计的电荷向适合OPLS的电荷进行线性映射
    def charge_scale(self):
        scaled_charges = []
        for _i in range(0,len(self.atom_types_list)):
            atom_type = self.atom_types_list[_i]
            if atom_type in ScaleDict:
                scale_factor, offset = ScaleDict[atom_type]
                scaled_charges.append(self.untreated_charges[_i] * scale_factor + offset)
            else:
                # 如果没有找到对应的缩放参数，则保持原始电荷不变
                scaled_charges.append(self.untreated_charges[_i])
        return scaled_charges        

    def charge_rescale(self):
        total_charge = sum(self.scaled_charges)
        target = self.target_total_charge
        if abs(total_charge - target) < 1e-6: # 如果总电荷已经是目标值，则不需要重缩放
            print(f"Total charge is already {target}. No rescaling needed.")
            return self.scaled_charges
        else:
            print(f"Total charge before rescaling: {total_charge}")
            # 分别计算正负电荷的总和
            _postive_charge, _negative_charge = 0.0, 0.0
            for _charge in self.scaled_charges:
                if _charge >= 0:
                    _postive_charge += _charge
                else:
                    _negative_charge += _charge
            # 计算修正因子
            correction_factor_p = 1 - ((total_charge - target) * _postive_charge) / (_postive_charge**2 + _negative_charge**2)
            correction_factor_n = 1 - ((total_charge - target) * _negative_charge) / (_postive_charge**2 + _negative_charge**2)
            # 分别对正负电荷进行修正
            rescaled_charges = []
            for _charge in self.scaled_charges:
                if _charge >= 0:
                    rescaled_charges.append(_charge * correction_factor_p)
                else:
                    rescaled_charges.append(_charge * correction_factor_n)
            total_rescaled_charge = sum(rescaled_charges)
            print(f"Total charge after rescaling: {total_rescaled_charge}")



        # 进行四舍五入并修正总电荷为目标值
        rounded_charges = [round(q, 4) for q in rescaled_charges] # 四舍五入到小数点后4位
        total_rounded = sum(rounded_charges)
        error = target - total_rounded  # 需要加上的总量使总和为目标值

        if abs(error) < 1e-8:
            print(f"Final total charge after rounding: {total_rounded:.8f}")
            return rounded_charges

        # Step 2: 确定修正方向和单元数
        unit = 0.0001
        n_units = int(round(error / unit))  # 总共需要加 n_units 个 unit
        # 例如 error = +0.0003 → n_units = +3；error = -0.0002 → n_units = -2

        if n_units == 0:
            print(f"Negligible rounding error: {error:.2e}")
            return rounded_charges

        # Step 3: 选择哪些原子来接收修正
        # 策略：优先选择非氢原子（假设氢电荷小且敏感），且电荷绝对值较大的原子
        # 如果不知道原子类型，可选所有原子，但跳过电荷为0的（避免引入虚假电荷）
        indices = list(range(len(rounded_charges)))

        # 可选：如果你有原子类型信息（如来自 mol2_graph），可以传入并过滤氢
        # 这里假设没有，就用所有原子，但按 |charge| 降序分配（更合理）
        indices.sort(key=lambda i: abs(rounded_charges[i]), reverse=True)

        # Step 4: 分配修正单元
        sign = 1 if n_units > 0 else -1
        remaining = abs(n_units)
        applied = 0

        for i in indices:
            if remaining <= 0:
                break
            # 每次最多分配1个 unit（即 ±0.0001）
            delta = sign * unit
            new_val = rounded_charges[i] + delta
            # 理论上 new_val 仍是4位小数，但为保险可 round
            rounded_charges[i] = round(new_val, 4)
            applied += 1
            remaining -= 1

        # Step 5: 安全检查
        final_total = sum(rounded_charges)
        if abs(final_total) > 1e-6:
            print(f"Warning: Final total charge is {final_total:.2e} after distributed correction.")
        else:
            print(f"Distributed {n_units}×{unit:.4f} corrections over {applied} atoms.")
            print(f"Final total charge after rounding: {final_total:.8f}")

        return rounded_charges


    def get_rescaled_charges(self):
        return self.charge_rescaled

if __name__ == "__main__":
    # 读取mol2文件
    mol2_graph = gp.parse_mol2_file("../PI-20.mol2")
    # 获取原子环境
    NeighborTree = gp.get_neighbors_tree(mol2_graph)  
    # 转换为原子类型的邻居树
    signatures =  gp.neighbor_tree_to_signature(NeighborTree, mol2_graph)
    # 创建 AtomType 实例
    #AtomCharge(signatures)
    from AtomType import AtomType
    AT = AtomType(signatures)
    atom_types_list = AT.get_atom_types_list()
    #print(atom_types_list)
    AC = AtomCharge(signatures,atom_types_list)
    charge_float = AC.get_rescaled_charges()