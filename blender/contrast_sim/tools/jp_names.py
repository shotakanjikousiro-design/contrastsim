"""血管名の日本語化（主要血管の辞書 + 左右の付与）。辞書に無いものは英語名のまま残す。"""
import re

BASE = {
    # --- 大動脈・弓部・頸部 ---
    "ascending aorta": "上行大動脈", "aortic arch": "大動脈弓", "thoracic aorta": "胸部大動脈",
    "abdominal aorta": "腹部大動脈", "brachiocephalic trunk": "腕頭動脈", "common carotid artery": "総頸動脈",
    "internal carotid artery": "内頸動脈", "external carotid artery": "外頸動脈", "subclavian artery": "鎖骨下動脈",
    "vertebral artery": "椎骨動脈", "basilar artery": "脳底動脈", "anterior cerebral artery": "前大脳動脈",
    "middle cerebral artery (m1-segment)": "中大脳動脈（M1）", "middle cerebral artery (m3-segment)": "中大脳動脈（M3）",
    "middle cerebral artery (m3 segment)": "中大脳動脈（M3）",
    "insular branches of middle cerebral artery (m2)": "中大脳動脈 島枝（M2）",
    "insular branches of middle cerebral artery (m2-segment)": "中大脳動脈 島枝（M2）",
    "posterior cerebral artery": "後大脳動脈", "anterior communicating artery": "前交通動脈",
    "posterior communicating artery": "後交通動脈", "superior cerebellar artery": "上小脳動脈",
    "anterior inferior cerebellar artery": "前下小脳動脈", "posterior inferior cerebellar artery": "後下小脳動脈",
    "ophthalmic artery": "眼動脈", "callosomarginal artery": "脳梁縁動脈", "pericallosal artery": "脳梁周囲動脈",
    "facial artery": "顔面動脈", "superficial temporal artery": "浅側頭動脈", "maxillary artery": "顎動脈",
    "lingual artery": "舌動脈", "occipital artery": "後頭動脈", "superior thyroid artery": "上甲状腺動脈",
    "inferior thyroid artery": "下甲状腺動脈", "thyrocervical trunk": "甲状頸動脈", "costocervical trunk": "肋頸動脈",
    "internal thoracic artery": "内胸動脈", "middle meningeal artery": "中硬膜動脈",
    "ascending pharyngeal artery": "上行咽頭動脈", "posterior auricular artery": "後耳介動脈",
    "transverse cervical artery": "頸横動脈", "suprascapular artery": "肩甲上動脈", "deep cervical artery": "深頸動脈",
    "anterior spinal artery": "前脊髄動脈",
    # --- 上肢 ---
    "axillary artery": "腋窩動脈", "brachial artery": "上腕動脈", "deep brachial artery": "上腕深動脈",
    "radial artery": "橈骨動脈", "ulnar artery": "尺骨動脈", "common interosseous artery": "総骨間動脈",
    "superficial palmar arch": "浅掌動脈弓", "deep palmar arch": "深掌動脈弓", "thoraco-acromial artery": "胸肩峰動脈",
    "thoracoacromial artery": "胸肩峰動脈", "lateral thoracic artery": "外側胸動脈", "subscapular artery": "肩甲下動脈",
    "circumflex scapular artery": "肩甲回旋動脈", "anterior circumflex humeral artery": "前上腕回旋動脈",
    "posterior circumflex humeral artery": "後上腕回旋動脈", "superior ulnar collateral artery": "上尺側側副動脈",
    "inferior ulnar collateral artery": "下尺側側副動脈", "middle collateral artery": "中側副動脈",
    "radial collateral artery": "橈側側副動脈",
    # --- 腹部内臓 ---
    "coeliac trunk": "腹腔動脈", "common hepatic artery": "総肝動脈", "proper hepatic artery": "固有肝動脈",
    "gastroduodenal artery": "胃十二指腸動脈", "left gastric artery": "左胃動脈", "right gastric artery": "右胃動脈",
    "splenic artery": "脾動脈", "right gastro-omental artery": "右胃大網動脈", "left gastro-omental artery": "左胃大網動脈",
    "superior pancreaticoduodenal artery": "上膵十二指腸動脈", "inferior pancreaticoduodenal artery": "下膵十二指腸動脈",
    "anterior inferior pancreaticoduodenal artery": "前下膵十二指腸動脈",
    "posterior inferior pancreaticoduodenal artery": "後下膵十二指腸動脈",
    "superior mesenteric artery": "上腸間膜動脈", "inferior mesenteric artery": "下腸間膜動脈",
    "middle colic artery": "中結腸動脈", "right colic artery": "右結腸動脈", "left colic artery": "左結腸動脈",
    "ileocolic artery": "回結腸動脈", "appendicular artery": "虫垂動脈", "jejunal arteries": "空腸動脈",
    "ileal arteries": "回腸動脈", "sigmoid arteries": "S状結腸動脈", "superior rectal artery": "上直腸動脈",
    "marginal artery": "辺縁動脈", "cystic artery": "胆嚢動脈", "right hepatic artery": "右肝動脈",
    "left hepatic artery": "左肝動脈", "renal artery": "腎動脈", "left renal artery": "左腎動脈",
    "right renal artery": "右腎動脈", "anterior branch of renal artery": "腎動脈 前枝",
    "posterior branch of renal artery": "腎動脈 後枝", "intrarenal arteries of left kidney": "左腎 腎内動脈",
    "intrarenal arteries of right kidney": "右腎 腎内動脈", "inferior suprarenal artery": "下副腎動脈",
    "middle suprarenal artery": "中副腎動脈", "superior suprarenal artery": "上副腎動脈",
    "inferior phrenic artery": "下横隔動脈", "left testicular artery": "左精巣動脈", "right testicular artery": "右精巣動脈",
    "lumbar arteries": "腰動脈", "median sacral artery": "正中仙骨動脈",
    "posterior intercostal arteries": "肋間動脈", "first posterior intercostal artery": "第1肋間動脈",
    # --- 骨盤・下肢 ---
    "common iliac artery": "総腸骨動脈", "external iliac artery": "外腸骨動脈", "internal iliac artery": "内腸骨動脈",
    "anterior division of internal iliac artery": "内腸骨動脈 前枝",
    "posterior division of internal iliac artery": "内腸骨動脈 後枝", "iliolumbar artery": "腸腰動脈",
    "superior gluteal artery": "上殿動脈", "inferior gluteal artery": "下殿動脈", "internal pudendal artery": "内陰部動脈",
    "obturator artery": "閉鎖動脈", "umbilical artery": "臍動脈", "inferior vesical artery": "下膀胱動脈",
    "middle rectal artery": "中直腸動脈", "lateral sacral arteries": "外側仙骨動脈", "inferior epigastric artery": "下腹壁動脈",
    "deep circumflex iliac artery": "深腸骨回旋動脈", "femoral artery": "大腿動脈", "deep femoral artery": "大腿深動脈",
    "lateral circumflex femoral artery": "外側大腿回旋動脈", "medial circumflex femoral artery": "内側大腿回旋動脈",
    "popliteal artery": "膝窩動脈", "anterior tibial artery": "前脛骨動脈", "posterior tibial artery": "後脛骨動脈",
    "fibular artery": "腓骨動脈", "dorsalis pedis artery": "足背動脈", "medial plantar artery": "内側足底動脈",
    "lateral plantar artery": "外側足底動脈", "arcuate artery": "弓状動脈", "deep plantar arch": "足底動脈弓",
    "descending genicular artery": "下行膝動脈",
    # --- 冠動脈・肺動脈 ---
    "left coronary artery": "左冠状動脈", "right coronary artery": "右冠状動脈",
    "anterior interventricular artery": "前室間枝（LAD）", "circumflex artery of heart": "回旋枝（LCX）",
    "pulmonary trunk": "肺動脈幹", "right pulmonary artery": "右肺動脈", "left pulmonary artery": "左肺動脈",
    "bifurcation of pulmonary trunk": "肺動脈分岐部",
    # --- 静脈 ---
    "superior vena cava": "上大静脈", "inferior vena cava (thoracic part)": "下大静脈（胸部）",
    "inferior vena cava (abdominal part)": "下大静脈（腹部）", "brachiocephalic vein": "腕頭静脈",
    "left brachiocephalic vein": "左腕頭静脈", "right brachiocephalic vein": "右腕頭静脈",
    "internal jugular vein": "内頸静脈", "external jugular vein": "外頸静脈", "anterior jugular vein": "前頸静脈",
    "subclavian vein": "鎖骨下静脈", "left subclavian vein": "左鎖骨下静脈", "right subclavian vein": "右鎖骨下静脈",
    "axillary vein": "腋窩静脈", "brachial veins": "上腕静脈", "cephalic vein": "橈側皮静脈", "basilic vein": "尺側皮静脈",
    "median cubital vein": "肘正中皮静脈", "median antebrachial vein": "前腕正中皮静脈", "radial veins": "橈骨静脈",
    "ulnar veins": "尺骨静脈", "dorsal venous network of hand": "手背静脈網", "vertebral vein": "椎骨静脈",
    "azygos vein": "奇静脈", "hemi-azygos vein": "半奇静脈", "accessory hemi-azygos vein": "副半奇静脈",
    "internal thoracic veins": "内胸静脈", "posterior intercostal veins": "肋間静脈", "lumbar veins": "腰静脈",
    "left ascending lumbar vein": "左上行腰静脈", "right ascending lumbar vein": "右上行腰静脈",
    "coronary sinus": "冠状静脈洞", "great cardiac vein": "大心臓静脈", "middle cardiac vein": "中心臓静脈",
    "small cardiac vein": "小心臓静脈", "hepatic veins": "肝静脈", "renal vein": "腎静脈",
    "left renal vein": "左腎静脈", "right renal vein": "右腎静脈", "intrarenal veins of left kidney": "左腎 腎内静脈",
    "intrarenal veins of right kidney": "右腎 腎内静脈", "left testicular vein": "左精巣静脈",
    "right testicular vein": "右精巣静脈", "hepatic portal vein": "門脈", "splenic vein": "脾静脈",
    "superior mesenteric vein": "上腸間膜静脈", "inferior mesenteric vein": "下腸間膜静脈",
    "left gastric vein": "左胃静脈", "right gastric vein": "右胃静脈", "left gastro-omental vein": "左胃大網静脈",
    "right gastro-omental vein": "右胃大網静脈", "middle colic vein": "中結腸静脈", "ileocolic vein": "回結腸静脈",
    "jejunal veins": "空腸静脈", "ileal veins": "回腸静脈", "paraumbilical veins": "臍傍静脈", "cystic vein": "胆嚢静脈",
    "common iliac vein": "総腸骨静脈", "external iliac vein": "外腸骨静脈", "internal iliac vein": "内腸骨静脈",
    "femoral vein": "大腿静脈", "deep femoral vein": "大腿深静脈", "great saphenous vein": "大伏在静脈",
    "small saphenous vein": "小伏在静脈", "popliteal vein": "膝窩静脈", "anterior tibial veins": "前脛骨静脈",
    "posterior tibial veins": "後脛骨静脈", "fibular veins": "腓骨静脈", "dorsal venous arch of foot": "足背静脈弓",
    "superior sagittal sinus": "上矢状静脈洞", "inferior sagittal sinus": "下矢状静脈洞", "straight sinus": "直静脈洞",
    "transverse sinus": "横静脈洞", "sigmoid sinus": "S状静脈洞", "confluence of sinuses": "静脈洞交会",
    "cavernous sinus": "海綿静脈洞", "superior petrosal sinus": "上錐体静脈洞", "inferior petrosal sinus": "下錐体静脈洞",
    "great cerebral vein": "大大脳静脈", "facial vein": "顔面静脈", "retromandibular vein": "下顎後静脈",
    "lingual vein": "舌静脈", "superior ophthalmic vein": "上眼静脈", "inferior ophthalmic vein": "下眼静脈",
    "right superior pulmonary vein": "右上肺静脈", "right inferior pulmonary vein": "右下肺静脈",
    "left superior pulmonary vein": "左上肺静脈", "left inferior pulmonary vein": "左下肺静脈",
    "inferior epigastric vein": "下腹壁静脈",
}
LUNG_SEG = {"apical": "肺尖", "posterior": "後上葉", "anterior": "前上葉", "lateral": "外側中葉", "medial": "内側中葉",
            "superior": "上-下葉", "medial basal": "内側肺底", "anterior basal": "前肺底", "lateral basal": "外側肺底",
            "posterior basal": "後肺底", "apicoposterior": "肺尖後", "superior lingular": "上舌", "inferior lingular": "下舌"}


def to_jp(name: str) -> str:
    base = re.sub(r"#\d+$", "", name)
    side = ""
    m = re.search(r"\.(l|r)$", base)
    if m:
        side = "（左）" if m.group(1) == "l" else "（右）"
        base = base[:-2]
    key = base.strip().lower()
    if key in BASE:
        return BASE[key] + side
    m = re.fullmatch(r"(.+?) segmental artery of (right|left) lung", key)
    if m and m.group(1) in LUNG_SEG:
        return ("右肺" if m.group(2) == "right" else "左肺") + LUNG_SEG[m.group(1)] + "区動脈"
    m = re.fullmatch(r"(superior|middle|inferior) lobar artery of (right|left) lung", key)
    if m:
        return ("右肺" if m.group(2) == "right" else "左肺") + {"superior": "上", "middle": "中", "inferior": "下"}[m.group(1)] + "葉動脈"
    m = re.fullmatch(r"(left|right) (.+)", key)
    if m and m.group(2) in BASE:
        return ("左" if m.group(1) == "left" else "右") + BASE[m.group(2)] + side
    return base + side
