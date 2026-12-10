#!/usr/bin/env python3
r"""
polish_and_index.py — 《超级范畴论》双栏排版统一规整与书末可点击索引生成工具。
特性：
  1. 严格区分环境优先级（Tier 1: definition/theorem/proposition/lemma/corollary 及其标题行 ->
     Tier 2: example/remark/codemirror/正文段落 -> Tier 3 兜底: pitfall/exercises/masterbox/intuition），
     确保索引页码精准指向正文首次正式定义/定理处，绝不误落章首导语或习题页！
  2. 严格遵循坑 8：禁止在数学、表格、绘图、代码块、标题或未闭合 $ 行插入 \idxtarget。
  3. 字母分组严格唯一有序：数字/符号条目单列 “0–9” 分组置于 A 之前，杜绝重复字母分组。
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent.parent
CH_DIR = ROOT / "latex" / "chapters"

BODY_CHAPTERS = [
    "01_categories.tex",
    "02_universal_properties.tex",
    "03_functors_natural_transformations.tex",
    "04_yoneda.tex",
    "05_limits_colimits.tex",
    "06_adjunctions.tex",
    "07_monads_comonads_algebras.tex",
    "08_kan_extensions.tex",
    "09_ccc_type_theory.tex",
    "10_abelian_categories.tex",
    "11_topos_theory.tex",
    "12_monoidal_linear_quantum.tex",
    "13_enriched_supercategories.tex",
    "14_algebraic_theories_regular_lpa.tex",
    "15_monad_composition_effects_act.tex",
    "16_fibrations_dependent_types.tex",
    "17_localization_derived_model.tex",
    "18_higher_categories_hott.tex",
]

# (slug, English Term, 中文术语, preferred_chapter, [match_patterns])
INDEX_TERMS: List[Tuple[str, str, str, str, List[str]]] = [
    ("abelian_cat", "Abelian category", "阿贝尔范畴", "10_", ["阿贝尔范畴（abelian", "称加性范畴", "阿贝尔范畴"]),
    ("additive_cat", "additive category", "加性范畴", "10_", ["加性范畴（additive", "加性范畴"]),
    ("additive_functor", "additive functor", "加性函子", "10_", ["加性函子（additive", "加性函子"]),
    ("adjoint_functor_thm", "Adjoint Functor Theorem (GAFT/SAFT)", "伴随函子存在定理", "06_", ["一般伴随函子定理", "Freyd 一般伴随", "伴随函子存在定理"]),
    ("adjoint_triple", "adjoint triple", "伴随三元组", "06_", ["伴随三元组", "上下取整三元组"]),
    ("adjunction", "adjunction / adjoint functors", "伴随 / 伴随函子", "06_", ["伴随（adjunction", "伴随函子"]),
    ("adt", "algebraic data type (ADT)", "代数数据类型", "02_", ["代数数据类型"]),
    ("anamorphism", "anamorphism (unfold)", "展开态射 / anamorphism", "07_", ["展开态射（anamorphism", "anamorphism"]),
    ("arrow", "arrow / morphism", "态射 / 箭矢", "01_", ["态射（morphism", "态射集", "态射"]),
    ("balanced_cat", "balanced category", "平衡范畴", "10_", ["平衡性（balancedness", "平衡性"]),
    ("beck_monadicity", "Beck's monadicity theorem", "Beck 单子性定理", "07_", ["Beck 单子性定理"]),
    ("bicategory", "bicategory (weak 2-category)", "双范畴（弱 2-范畴）", "18_", ["双范畴（bicategory", "弱 2-范畴", "双范畴"]),
    ("bifunctor", "bifunctor", "双函子", "03_", ["双函子（bifunctor", "双函子"]),
    ("biproduct", "biproduct", "双积", "10_", ["双积（biproduct", "双积"]),
    ("brouwer_fixed_point", "Brouwer fixed-point theorem", "Brouwer 不动点定理", "03_", ["Brouwer 不动点定理"]),
    ("cartesian_closed", "Cartesian closed category (CCC)", "笛卡尔闭范畴", "09_", ["笛卡尔闭范畴（cartesian", "笛卡尔闭范畴"]),
    ("catamorphism", "catamorphism (fold)", "折合态射 / catamorphism", "07_", ["折合态射（catamorphism", "catamorphism"]),
    ("category", "category", "范畴", "01_", ["一个\\textbf{范畴", "范畴的公理", "范畴由"]),
    ("category_of_elements", "category of elements", "元素范畴", "04_", ["元素范畴（category of elements", "元素范畴"]),
    ("cayley_theorem", "Cayley's theorem", "Cayley 定理", "04_", ["Cayley 定理"]),
    ("chain_complex", "chain complex", "链复形", "10_", ["链复形（chain complex", "链复形"]),
    ("church_encoding", "Church encoding", "Church 编码", "04_", ["Church 编码", "Church"]),
    ("classifying_topos", "classifying topos", "分类 Topos", "11_", ["分类 Topos"]),
    ("coalgebra", "coalgebra ($F$-coalgebra)", "$F$-余代数", "07_", ["$F$-余代数"]),
    ("cocone", "cocone", "余锥", "05_", ["余锥（cocone", "余锥"]),
    ("codensity_monad", "codensity monad", "余稠密单子", "08_", ["余稠密单子（codensity", "余稠密单子"]),
    ("coend", "coend", "余端", "08_", ["余端（coend", "余端"]),
    ("coequalizer", "coequalizer", "余等化子", "05_", ["余等化子（coequalizer", "余等化子"]),
    ("coherence_thm", "coherence theorem (Mac Lane)", "Mac Lane 相干定理", "12_", ["Mac Lane--Kelly 相干定理", "相干定理"]),
    ("coimage", "coimage", "余像", "10_", ["余像（coimage", "余像"]),
    ("cokernel", "cokernel", "余核", "10_", ["余核（cokernel", "余核"]),
    ("colimit", "colimit", "余极限", "05_", ["余极限（colimit", "余极限"]),
    ("comma_cat", "comma category", "逗号范畴", "06_", ["逗号范畴（comma", "逗号范畴"]),
    ("commutative_diagram", "commutative diagram", "交换图", "01_", ["交换的（commutative", "交换图"]),
    ("comonad", "comonad", "余单子", "07_", ["余单子（comonad", "余单子"]),
    ("complete_cat", "complete / cocomplete category", "完备 / 余完备范畴", "05_", ["完备范畴", "小完备", "完备的"]),
    ("composition", "composition", "复合", "01_", ["复合运算", "态射复合"]),
    ("cone", "cone", "锥", "05_", ["称为\\textbf{锥", "上的锥", "锥（cone", "一个锥"]),
    ("contravariant", "contravariant functor", "逆变函子", "03_", ["逆变函子（contravariant", "逆变函子"]),
    ("coproduct", "coproduct", "余积", "02_", ["余积（coproduct", "余积"]),
    ("counit", "counit of adjunction", "余单位", "06_", ["余单位（counit", "余单位"]),
    ("coyoneda", "Coyoneda lemma / fusion", "余米田引理", "04_", ["切换至米田表示后", "Coyoneda", "余米田"]),
    ("cps", "continuation-passing style (CPS)", "续延传递风格（CPS）", "04_", ["续延传递风格", "CPS"]),
    ("curry_howard_lambek", "Curry--Howard--Lambek correspondence", "Curry--Howard--Lambek 对应", "09_", ["Curry--Howard--Lambek"]),
    ("currying", "currying / exponential transpose", "柯里化", "09_", ["柯里化（currying", "柯里化"]),
    ("derived_functor", "derived functor (Ext, Tor)", "导出函子", "10_", ["导出函子（derived", "导出函子"]),
    ("diagram", "diagram", "图（函子）", "05_", ["形状为 $\\cat{J}$ 的图", "图（diagram"]),
    ("dinatural", "dinatural transformation", "双自然变换", "08_", ["双自然变换（dinatural", "双自然变换"]),
    ("duality", "duality principle", "对偶原理", "01_", ["对偶原理（duality", "对偶原理"]),
    ("eckmann_hilton", "Eckmann--Hilton argument", "Eckmann--Hilton 论证", "18_", ["Eckmann--Hilton"]),
    ("eilenberg_moore", "Eilenberg--Moore category", "Eilenberg--Moore 范畴", "07_", ["Eilenberg--Moore 范畴", "Eilenberg--Moore"]),
    ("elementary_topos", "elementary topos", "初等 Topos", "11_", ["初等 Topos（elementary", "初等 Topos"]),
    ("end", "end", "端", "08_", ["的\\textbf{端（end", "端（end", "称为 $P$ 的端"]),
    ("enriched_cat", "enriched category", "丰富范畴", "13_", ["丰富范畴（", "丰富范畴"]),
    ("epimorphism", "epimorphism (epi)", "满态射", "01_", ["满态射（epimorphism", "满态射"]),
    ("equalizer", "equalizer", "等化子", "05_", ["等化子（equalizer", "等化子"]),
    ("equivalence_cat", "equivalence of categories", "范畴等价", "03_", ["等价（equivalence of categories", "范畴的等价"]),
    ("essentially_surjective", "essentially surjective functor", "本质满函子", "03_", ["本质满（essentially", "本质满"]),
    ("exact_functor", "exact / left-exact / right-exact functor", "正合 / 左正合 / 右正合函子", "10_", ["左正合（left exact", "正合函子"]),
    ("exact_sequence", "exact sequence", "正合列", "10_", ["正合列（exact", "在 $y$ 处正合", "正合列"]),
    ("exponential", "exponential object", "指数对象", "09_", ["指数对象（exponential", "指数对象"]),
    ("f_algebra", "$F$-algebra", "$F$-代数", "07_", ["$F$-代数（", "一个 \\textbf{$F$-代数", "$F$-代数"]),
    ("faithful_functor", "faithful / full functor", "忠实 / 满函子", "03_", ["忠实（faithful", "满忠实", "忠实"]),
    ("five_lemma", "Five Lemma", "五引理", "10_", ["五引理（Five Lemma", "五引理"]),
    ("free_functor", "free / forgetful functor", "自由 / 遗忘函子", "03_", ["遗忘函子（forgetful", "遗忘函子"]),
    ("freyd_mitchell", "Freyd--Mitchell embedding theorem", "Freyd--Mitchell 嵌入定理", "10_", ["Freyd--Mitchell 嵌入定理"]),
    ("frobenius_monoid", "Frobenius monoid", "Frobenius 幺半群", "15_", ["Frobenius 结构", "Frobenius 幺半群"]),
    ("fubini_coend", "Fubini theorem (ends/coends)", "Fubini 定理", "08_", ["端与余端的 Fubini 定理", "Fubini 定理"]),
    ("functor", "functor", "函子", "03_", ["函子、逆变函子与双函子", "协变函子（", "一个\\textbf{函子", "函子（functor"]),
    ("functor_cat", "functor category", "函子范畴", "03_", ["函子范畴（functor category", "函子范畴"]),
    ("galois_connection", "Galois connection", "Galois 连接", "06_", ["Galois 连接（Galois", "Galois 连接"]),
    ("geometric_morphism", "geometric morphism", "几何态射", "11_", ["几何态射（geometric", "几何态射"]),
    ("giraud_thm", "Giraud's theorem", "Giraud 定理", "11_", ["Giraud 刻画定理", "Giraud"]),
    ("grothendieck_topos", "Grothendieck topos", "Grothendieck Topos", "11_", ["\\textbf{Grothendieck Topos}", "Grothendieck Topos"]),
    ("groupoid", "groupoid", "群胚", "01_", ["群胚（groupoid", "群胚"]),
    ("heyting_algebra", "Heyting algebra", "Heyting 代数", "11_", ["Heyting 代数（Heyting", "Heyting 代数"]),
    ("hom_functor", "Hom-functor", "Hom-函子", "04_", ["态射函子与可表函子", "协变态射函子", "Hom-函子", "态射集函子"]),
    ("homology", "homology", "同调", "10_", ["链复形、同调与链同伦", "同调对象", "同调（homology", "同调群"]),
    ("horizontal_comp", "horizontal composition", "水平复合", "03_", ["横向复合（horizontal", "水平复合"]),
    ("hypergraph_cat", "hypergraph category", "超图范畴", "15_", ["超图范畴（hypergraph", "超图范畴"]),
    ("image", "image", "像", "10_", ["像（image", "\\Img(f)"]),
    ("infinity_cat", "$(\\infty,1)$-category / quasi-category", "$(\\infty,1)$-范畴 / 拟范畴", "18_", ["拟范畴（quasi-category", "拟范畴"]),
    ("initial_object", "initial object", "始对象", "02_", ["始对象（initial", "始对象"]),
    ("injective_obj", "injective / projective object", "内射 / 投射对象", "10_", ["投射对象（projective", "投射对象"]),
    ("interchange_law", "interchange law", "互换律", "03_", ["互换律 / Interchange Law", "互换律"]),
    ("internal_language", "internal language (Mitchell--B\\'enabou)", "内部语言", "11_", ["Mitchell--Bénabou 内部语言", "内部语言"]),
    ("isomorphism", "isomorphism", "同构", "01_", ["同构（isomorphism", "同构态射"]),
    ("kan_extension", "Kan extension (left / right)", "Kan 扩张（左 / 右）", "08_", ["左 Kan 扩张（left Kan", "Kan 扩张"]),
    ("kernel", "kernel", "核", "10_", ["核（kernel", "的核"]),
    ("kleisli_cat", "Kleisli category", "Kleisli 范畴", "07_", ["Kleisli 范畴（Kleisli", "Kleisli 范畴"]),
    ("kripke_joyal", "Kripke--Joyal semantics", "Kripke--Joyal 语义", "11_", ["Kripke--Joyal 语义", "Kripke--Joyal"]),
    ("lambek_lemma", "Lambek's lemma", "Lambek 引理", "07_", ["Lambek 引理"]),
    ("lawvere_fixed_point", "Lawvere's fixed-point theorem", "Lawvere 不动点定理", "09_", ["Lawvere 不动点定理"]),
    ("lawvere_metric", "Lawvere metric space", "Lawvere 度量空间", "13_", ["Lawvere 度量空间"]),
    ("lens_optics", "lens / profunctor optics", "透镜 / 光学组件", "15_", ["Profunctor Optics", "透镜（Lens", "光学组件"]),
    ("limit", "limit", "极限", "05_", ["极限（limit", "极限锥"]),
    ("locally_small", "locally small / small category", "局部小 / 小范畴", "01_", ["局部小范畴（locally small", "局部小"]),
    ("monad", "monad (triple)", "单子", "07_", ["单子（monad", "一个\\textbf{单子"]),
    ("monoid_cat", "monoid as one-object category", "单对象范畴（幺半群）", "01_", ["去环化（delooping", "单对象小范畴"]),
    ("monoidal_cat", "monoidal category", "幺半范畴", "12_", ["幺半范畴（monoidal", "幺半范畴"]),
    ("monomorphism", "monomorphism (mono)", "单态射", "01_", ["单态射（monomorphism", "单态射"]),
    ("natural_iso", "natural isomorphism", "自然同构", "03_", ["自然同构（natural isomorphism", "自然同构"]),
    ("natural_numbers_obj", "natural numbers object (NNO)", "自然数对象", "02_", ["自然数对象（natural numbers", "自然数对象"]),
    ("natural_trans", "natural transformation", "自然变换", "03_", ["自然变换（natural transformation", "自然变换"]),
    ("ninja_yoneda", "Ninja Yoneda lemma", "忍者米田引理", "08_", ["忍者米田引理"]),
    ("opposite_cat", "opposite category", "对偶范畴", "01_", ["对偶范畴（opposite", "对偶范畴"]),
    ("parametricity", "parametricity / free theorem", "参数多态 / 免费定理", "03_", ["参数多态（parametric", "免费定理"]),
    ("pointwise_kan", "pointwise Kan extension", "逐点 Kan 扩张", "08_", ["逐点左 Kan 扩张", "逐点 Kan 扩张"]),
    ("preadditive_cat", "preadditive category", "预加性范畴", "10_", ["预加性范畴（preadditive", "预加性范畴"]),
    ("preorder_cat", "preorder as thin category", "预序（瘦范畴）", "01_", ["瘦范畴精确等同于预序集", "预序（Preorder"]),
    ("presheaf", "presheaf", "预层", "03_", ["预层（presheaf", "预层"]),
    ("product", "product", "积", "02_", ["（二元）积（binary product", "范畴积"]),
    ("profunctor", "profunctor", "副函子", "03_", ["副函子（profunctor", "副函子"]),
    ("pullback", "pullback (fiber product)", "拉回（纤维积）", "05_", ["拉回（pullback", "拉回方框", "拉回"]),
    ("pushout", "pushout", "推出", "05_", ["推出（pushout", "推出"]),
    ("quantifiers_adj", "quantifiers as adjoints", "量词作为伴随", "06_", ["一阶逻辑量词即伴随", "量词规则"]),
    ("rapl", "RAPL (right adjoints preserve limits)", "右伴随保极限定理", "06_", ["RAPL / LAPC 定理", "RAPL"]),
    ("reflective_subcat", "reflective subcategory", "反射子范畴", "06_", ["反射子范畴（reflective", "反射子范畴"]),
    ("representable", "representable functor", "可表函子", "04_", ["可表函子]", "可表的（representable", "可表函子（representable", "可表预层"]),
    ("sheaf", "sheaf", "层", "11_", ["是一个\\textbf{层（sheaf", "层（sheaf", "层粘合公理"]),
    ("sieve", "sieve", "筛", "11_", ["筛（sieve", "筛"]),
    ("skeleton", "skeleton of a category", "骨架范畴", "03_", ["骨架范畴（skeletal", "骨架"]),
    ("slice_cat", "slice category", "切片范畴", "01_", ["切片范畴（Slice", "切片范畴"]),
    ("snake_lemma", "Snake Lemma", "蛇引理", "10_", ["蛇引理（Snake Lemma", "蛇引理"]),
    ("split_mono_epi", "split mono / split epi", "分裂单态射 / 分裂满态射", "01_", ["分裂单态射（split", "分裂满态射（split"]),
    ("stlc", "simply typed $\\lambda$-calculus (STLC)", "简单类型 $\\lambda$ 演算", "09_", ["简单类型 $\\lambda$-演算", "简单类型"]),
    ("string_diagram", "string diagram", "弦图", "12_", ["弦图（string diagrams", "弦图"]),
    ("subobject_classifier", "subobject classifier", "子对象分类子", "11_", ["子对象分类子（subobject", "子对象分类子"]),
    ("terminal_object", "terminal object", "终对象", "02_", ["终对象（terminal", "终对象"]),
    ("triangle_identities", "triangle identities", "三角恒等式", "06_", ["三角恒等式（triangle", "三角恒等式"]),
    ("two_category", "2-category", "2-范畴", "18_", ["（严格）2-范畴", "严格 2-范畴", "2-范畴"]),
    ("unit_adj", "unit of adjunction", "单位（伴随）", "06_", ["单位（unit", "单位与余单位"]),
    ("universal_element", "universal element", "泛元素", "04_", ["泛元素（universal element", "泛元素"]),
    ("universal_property", "universal property", "泛性质", "02_", ["泛性质（universal", "满足如下泛性质", "泛性质"]),
    ("yoneda_embedding", "Yoneda embedding", "米田嵌入", "04_", ["米田嵌入（Yoneda embedding", "米田嵌入"]),
    ("yoneda_lemma", "Yoneda lemma", "米田引理", "04_", ["米田引理]", "米田引理"]),
    ("zero_object", "zero object", "零对象", "10_", ["零对象（zero object", "零对象"]),
    # --- 扩展章节新增词条（第 1、12--18 章） ---
    ("grothendieck_universe", "Grothendieck universe", "Grothendieck 宇宙", "01_", ["Grothendieck 宇宙公理", "Grothendieck 宇宙"]),
    ("applicative_functor", "Applicative functor", "应用函子（Applicative）", "12_", ["\\texttt{Applicative}", "应用函子"]),
    ("lax_monoidal_functor", "lax / strong monoidal functor", "Lax / 强幺半函子", "12_", ["Lax 幺半函子", "松弛幺半函子", "幺半函子"]),
    ("closed_monoidal_cat", "closed monoidal category", "闭幺半范畴", "12_", ["闭幺半范畴（", "闭幺半范畴"]),
    ("fox_theorem", "Fox's theorem", "Fox 定理", "12_", ["Fox 定理", "Fox"]),
    ("linear_logic", "linear logic", "线性逻辑", "12_", ["线性逻辑（", "线性逻辑"]),
    ("braided_monoidal_cat", "braided monoidal category", "辫幺半范畴", "12_", ["辫幺半范畴（", "辫幺半范畴"]),
    ("compact_closed_cat", "compact closed / rigid category", "紧闭 / 刚性范畴", "12_", ["紧闭范畴（", "刚性幺半范畴", "紧闭范畴"]),
    ("dagger_smc", "dagger symmetric monoidal category", "匕首对称幺半范畴", "12_", ["匕首对称幺半范畴", "匕首范畴"]),
    ("categorical_trace", "categorical trace / dimension", "范畴迹与维数", "12_", ["范畴迹（", "范畴迹"]),
    ("change_of_base", "change of base (enriched)", "基变换（丰富范畴）", "13_", ["基变换（change of base", "基变换"]),
    ("quantale", "quantale", "Quantale（量子格）", "13_", ["Quantale", "quantale"]),
    ("supercategory", "supercategory ($\\mathbf{SVect}$-enriched)", "超范畴（$\\mathbf{SVect}$-丰富）", "13_", ["超范畴（supercategory", "超范畴"]),
    ("koszul_sign_rule", "Koszul sign rule / super-interchange", "Koszul 符号律与超互换律", "13_", ["超互换律", "Koszul 符号"]),
    ("supertrace", "supertrace / superdimension", "超迹 / 超维数", "13_", ["超迹", "超维数"]),
    ("enriched_yoneda", "enriched Yoneda lemma", "丰富米田引理", "13_", ["丰富米田引理"]),
    ("weighted_limit", "weighted limit / colimit", "加权极限 / 余极限", "13_", ["加权极限（", "加权极限"]),
    ("day_convolution", "Day convolution", "Day 卷积", "13_", ["Day 卷积"]),
    ("lawvere_theory", "Lawvere theory", "Lawvere 理论", "14_", ["Lawvere 理论（", "Lawvere 理论"]),
    ("sketch", "sketch (FP / FL sketch)", "草图（有限积 / 有限极限）", "14_", ["有限积草图", "草图（sketch", "草图"]),
    ("multicategory", "multicategory / operad", "多范畴 / 算畴（Operad）", "14_", ["多范畴（multicategory", "算畴（operad", "算畴"]),
    ("ofs", "orthogonal factorization system (OFS)", "正交分解系统", "14_", ["正交分解系统（", "正交分解系统"]),
    ("regular_cat", "regular category", "正则范畴", "14_", ["正则范畴（regular", "正则范畴"]),
    ("barr_exact_cat", "Barr-exact category", "Barr-正合范畴", "14_", ["Barr-正合范畴", "正合范畴"]),
    ("filtered_colimit", "filtered colimit", "过滤余极限", "14_", ["过滤余极限", "过滤范畴"]),
    ("locally_presentable_cat", "locally presentable / accessible category", "局部可表示 / 可及范畴", "14_", ["局部可表示范畴", "可及范畴"]),
    ("distributive_law", "Beck distributive law", "Beck 分配律", "15_", ["分配律（distributive law", "Beck 分配律"]),
    ("traversable_functor", "Traversable functor", "可遍历函子（Traversable）", "15_", ["\\texttt{Traversable}", "可遍历"]),
    ("free_monad", "free monad / cofree comonad", "自由单子 / 余自由余单子", "15_", ["自由单子（free monad", "自由单子"]),
    ("monad_transformer", "monad transformer", "单子变换器", "15_", ["单子变换器"]),
    ("algebraic_effects", "algebraic effects and handlers", "代数效应与处理器", "15_", ["代数效应与处理器", "代数效应"]),
    ("prop", "PROP", "PROP（积与置换范畴）", "15_", ["PROP（", "PROP"]),
    ("tambara_module", "Tambara module", "Tambara 模", "15_", ["Tambara 模"]),
    ("polynomial_functor", "polynomial functor ($\\mathbf{Poly}$)", "多项式函子（$\\mathbf{Poly}$）", "15_", ["多项式函子（", "多项式函子"]),
    ("cartesian_morphism", "Cartesian morphism", "笛卡尔态射", "16_", ["笛卡尔态射（", "笛卡尔态射"]),
    ("grothendieck_fibration", "Grothendieck fibration", "Grothendieck 纤维化", "16_", ["Grothendieck 纤维化", "纤维化"]),
    ("grothendieck_construction", "Grothendieck construction", "Grothendieck 构造", "16_", ["Grothendieck 构造"]),
    ("hyperdoctrine", "hyperdoctrine", "超教义（Hyperdoctrine）", "16_", ["超教义（", "超教义"]),
    ("beck_chevalley", "Beck--Chevalley condition", "Beck--Chevalley 条件", "16_", ["Beck--Chevalley 条件", "Beck--Chevalley"]),
    ("frobenius_reciprocity", "Frobenius reciprocity", "Frobenius 互反律", "16_", ["Frobenius 互反律"]),
    ("lccc", "locally Cartesian closed category (LCCC)", "局部笛卡尔闭范畴", "16_", ["局部笛卡尔闭范畴（", "局部笛卡尔闭范畴"]),
    ("cwf", "category with families (CwF)", "族范畴（CwF）", "16_", ["族范畴（", "CwF"]),
    ("localization", "localization of a category", "范畴局部化", "17_", ["局部化（localization", "范畴局部化", "局部化"]),
    ("calculus_of_fractions", "calculus of fractions (Ore)", "分式演算（Ore 条件）", "17_", ["右分式演算", "分式演算"]),
    ("triangulated_cat", "triangulated category", "三角范畴", "17_", ["三角范畴（triangulated", "三角范畴"]),
    ("derived_cat", "derived category", "导出范畴", "17_", ["导出范畴（derived", "导出范畴"]),
    ("weak_factorization", "weak factorization system (WFS)", "弱分解系统", "17_", ["弱分解系统（", "弱分解系统"]),
    ("model_cat", "Quillen model category", "Quillen 模型范畴", "17_", ["模型范畴（model", "Quillen 模型范畴"]),
    ("homotopy_limit", "homotopy limit / colimit", "同伦极限 / 余极限", "17_", ["同伦推出", "同伦拉回", "同伦极限"]),
    ("quillen_adjunction", "Quillen adjunction / equivalence", "Quillen 伴随 / 等价", "17_", ["Quillen 伴随", "Quillen 等价"]),
    ("mate_correspondence", "mate correspondence", "配偶对应（Mates）", "18_", ["配偶对应", "配偶演算"]),
    ("double_cat", "double category", "二重范畴", "18_", ["二重范畴（double", "二重范畴"]),
    ("virtual_equipment", "companion / conjoint / virtual equipment", "伴侣、共轭与虚拟装备", "18_", ["虚拟装备", "伴侣与共轭", "伴侣"]),
    ("simplicial_set", "simplicial set / nerve", "单纯集与神经", "18_", ["单纯集（simplicial", "单纯集"]),
    ("kan_complex", "Kan complex ($\\infty$-groupoid)", "Kan 复形（$\\infty$-群胚）", "18_", ["Kan 复形"]),
    ("straightening", "straightening / unstraightening", "拉直 / 反拉直定理", "18_", ["拉直", "Straightening"]),
    ("infty_cosmos", "$\\infty$-cosmos", "$\\infty$-宇宙", "18_", ["$\\infty$-宇宙"]),
    ("stable_infty_cat", "stable $\\infty$-category", "稳定 $\\infty$-范畴", "18_", ["稳定 $\\infty$-范畴"]),
    ("hott_univalence", "Homotopy Type Theory / Univalence Axiom", "同伦类型论与单价公理", "18_", ["单价公理", "同伦类型论"]),
]

UNSAFE_ENVS = {
    "haskellcode", "tscode", "verbatim", "tikzcd", "tikzpicture",
    "tabular", "tabularx", "align", "align*", "equation", "equation*",
    "gather", "gather*", "multline", "multline*", "cases", "array", "adjustbox",
}
TIER1_ENVS = {"definition", "theorem", "proposition", "lemma", "corollary"}
DEFER_ENVS = {"intuition", "masterbox", "pitfall", "exercises"}


def is_safe_anchor_line(line: str, env_stack: List[str], in_disp_math: bool) -> bool:
    r"""严格遵循坑 8：禁止在数学、表格、绘图、代码块、标题或未闭合 $ 行插入 \idxtarget。"""
    if in_disp_math or any(e in UNSAFE_ENVS for e in env_stack):
        return False
    s = line.strip()
    if not s or s.startswith("%"):
        return False
    bad_starts = (
        r"\chapter", r"\section", r"\subsection", r"\subsubsection",
        r"\begin{", r"\end{", r"\caption", r"\label", r"\centering",
        r"\toprule", r"\midrule", r"\bottomrule", r"\[", r"\]",
    )
    if s.startswith(bad_starts):
        return False
    if "&" in s and r"\&" not in s:
        return False
    if r"\\" in s:
        return False
    if len(re.findall(r"(?<!\\)\$", s)) % 2 != 0:
        return False
    return True


def inject_index_anchors() -> Dict[str, Tuple[bool, str, int, int]]:
    r"""在第 1–12 章按“定义/定理优先、避开章首导语”原则安全插入 \idxtarget{idx:<slug>}。"""
    chapter_lines: Dict[str, List[str]] = {}
    for fname in BODY_CHAPTERS:
        p = CH_DIR / fname
        txt = re.sub(r"\\idxtarget\{idx:[^{}]+\}", "", p.read_text(encoding="utf-8"))
        chapter_lines[fname] = txt.splitlines()

    # 预计算每个文件每一行的 (env_stack, in_disp, is_safe)
    meta: Dict[str, List[Tuple[List[str], bool, bool]]] = {}
    for fname, lines in chapter_lines.items():
        env_stack: List[str] = []
        in_disp = False
        file_meta = []
        for ln in lines:
            safe = is_safe_anchor_line(ln, env_stack, in_disp)
            file_meta.append((list(env_stack), in_disp, safe))
            s = ln.strip()
            if not s.startswith("%"):
                for mb in re.finditer(r"\\begin\{([^{}]+)\}", ln):
                    env_stack.append(mb.group(1))
                for me in re.finditer(r"\\end\{([^{}]+)\}", ln):
                    en = me.group(1)
                    for k in range(len(env_stack) - 1, -1, -1):
                        if env_stack[k] == en:
                            env_stack.pop(k)
                            break
                if r"\[" in ln and r"\]" not in ln:
                    in_disp = True
                elif r"\]" in ln and r"\[" not in ln:
                    in_disp = False
        meta[fname] = file_meta

    def first_safe_inside(fname: str, start_idx: int) -> int | None:
        lines = chapter_lines[fname]
        fmeta = meta[fname]
        for j in range(start_idx, min(len(lines), start_idx + 12)):
            if fmeta[j][2]:
                return j
        return None

    def find_best_in_file(fname: str, patterns: List[str]) -> Tuple[int, int] | None:
        """返回 (tier, line_idx)，tier 越小越优：0=Tier1(含标题命中), 1=Tier2(正文/例/注), 2=Tier3(兜底)。"""
        lines = chapter_lines[fname]
        fmeta = meta[fname]
        best: Tuple[int, int, int] | None = None  # (tier, pat_rank, line_idx)

        for pat_rank, pat in enumerate(patterns):
            for idx, ln in enumerate(lines):
                if pat not in ln:
                    continue
                stack, _disp, safe = fmeta[idx]
                s = ln.strip()
                # 检查是否命中 Tier 1 环境的 \begin{definition}[...] 标题行
                m_t1_hdr = re.match(r"^\\begin\{(definition|theorem|proposition|lemma|corollary)\}", s)
                if m_t1_hdr:
                    target_idx = first_safe_inside(fname, idx + 1)
                    if target_idx is not None:
                        cand = (0, pat_rank, target_idx)
                        if best is None or cand < best:
                            best = cand
                    continue

                if not safe:
                    continue

                if any(e in TIER1_ENVS for e in stack):
                    tier = 0
                elif any(e in DEFER_ENVS for e in stack):
                    tier = 2
                else:
                    tier = 1

                cand = (tier, pat_rank, idx)
                if best is None or cand < best:
                    best = cand

        return (best[0], best[2]) if best is not None else None

    inserts: Dict[Tuple[str, int], List[str]] = {}
    anchored: Dict[str, Tuple[bool, str, int, int]] = {}

    for slug, _en, _cn, pref, pats in INDEX_TERMS:
        # 优先在指定主章节中找 Tier 0 / Tier 1；若无再跨章兜底
        pref_files = [fn for fn in BODY_CHAPTERS if fn.startswith(pref)]
        other_files = [fn for fn in BODY_CHAPTERS if not fn.startswith(pref)]
        chosen = None

        for fn in pref_files:
            res = find_best_in_file(fn, pats)
            if res is not None:
                chosen = (fn, res[1], res[0])
                break
        if chosen is None:
            for fn in other_files:
                res = find_best_in_file(fn, pats)
                if res is not None:
                    chosen = (fn, res[1], res[0])
                    break

        if chosen is not None:
            fn, line_idx, tier = chosen
            inserts.setdefault((fn, line_idx), []).append(f"\\idxtarget{{idx:{slug}}}")
            anchored[slug] = (True, fn, line_idx + 1, tier)
        else:
            anchored[slug] = (False, "", 0, 9)

    for (fn, line_idx), tags in inserts.items():
        ln = chapter_lines[fn][line_idx]
        tag_str = "".join(tags)
        m_item = re.match(r"^(\s*\\item(?:\[[^\]]*\])?\s*(?:\\(?:easy|med|hard|codeex)\s*)?)", ln)
        if m_item:
            pos = m_item.end()
            chapter_lines[fn][line_idx] = ln[:pos] + tag_str + ln[pos:]
        else:
            leading = len(ln) - len(ln.lstrip(" "))
            chapter_lines[fn][line_idx] = ln[:leading] + tag_str + ln[leading:]

    for fname, lines in chapter_lines.items():
        (CH_DIR / fname).write_text("\n".join(lines) + "\n", encoding="utf-8")

    return anchored


def classify_bucket_and_sort(en: str) -> Tuple[int, str, str]:
    """返回 (组序, 组标题, 排序键)，严格避免重复字母分组并保证词头自然排序。"""
    if en.startswith("2-"):
        return (0, "0--9 \\& 符号", "0_" + en.lower())
    if en.startswith("$(\\infty") or en.startswith("$\\infty"):
        return (0, "0--9 \\& 符号", "1_" + en.lower())
    # 剥离括号注释并将连字符/标点视作空格，确保 monad (triple) < monad transformer、
    # Beck--Chevalley < Beck distributive law、$F$-algebra < faithful
    no_paren = re.sub(r"\([^)]*\)", "", en)
    cleaned = re.sub(r"[^A-Za-z0-9]+", " ", no_paren).strip()
    letter = cleaned[0].upper() if cleaned and cleaned[0].isalpha() else "0--9 \\& 符号"
    order = (ord(letter) - ord("A") + 1) if len(letter) == 1 else 0
    return (order, letter, cleaned.lower())


def write_index_file(anchored: Dict[str, Tuple[bool, str, int, int]]) -> int:
    sorted_terms = sorted(INDEX_TERMS, key=lambda item: classify_bucket_and_sort(item[1]))

    lines = [
        r"\chapter*{名词索引（英中对照）}",
        r"\addcontentsline{toc}{chapter}{名词索引\texorpdfstring{\quad}{ }（英中对照）}",
        r"\markboth{名词索引}{名词索引}",
        "",
        r"\begingroup",
        r"\providecommand{\catindexhead}[1]{%",
        r"  \par\addvspace{6pt plus 2pt minus 1pt}%",
        r"  \noindent\begin{minipage}{\linewidth}%",
        r"    \noindent{\large\bfseries\color{PrimaryNavy}#1}\par",
        r"    \nointerlineskip\vspace{2pt}%",
        r"    \noindent{\color{RuleGray}\rule{\linewidth}{0.5pt}}\par",
        r"    \vspace{2pt}%",
        r"  \end{minipage}\par\nobreak",
        r"}",
        r"\providecommand{\catindexitem}[3][]{%",
        r"  \hangindent=1.4em\hangafter=1\noindent #2\quad #3%",
        r"  \if\relax\detokenize{#1}\relax\else",
        r"    {\color{RuleGray}\dotfill}\,{\footnotesize\color{PrimaryNavy}\pageref{#1}}%",
        r"  \fi\par",
        r"}",
        r"\setlength{\columnsep}{2em}",
        r"\begin{multicols}{2}",
        r"\small",
        r"\raggedright",
        r"\setlength{\parskip}{1.8pt plus 0.4pt}",
        "",
    ]

    cur_bucket = ""
    linked_cnt = 0
    for slug, en, cn, _pref, _pats in sorted_terms:
        _, bucket, _ = classify_bucket_and_sort(en)
        if bucket != cur_bucket:
            cur_bucket = bucket
            lines.append(f"\\catindexhead{{{bucket}}}")
        if anchored.get(slug, (False, "", 0))[0]:
            lines.append(f"\\catindexitem[idx:{slug}]{{{en}}}{{{cn}}}")
            linked_cnt += 1
        else:
            lines.append(f"\\catindexitem{{{en}}}{{{cn}}}")

    lines.extend(["", r"\end{multicols}", r"\endgroup", ""])
    (CH_DIR / "app_d_index.tex").write_text("\n".join(lines), encoding="utf-8")
    return linked_cnt


def main() -> None:
    anchored = inject_index_anchors()
    linked = write_index_file(anchored)
    missed = [slug for slug, info in anchored.items() if not info[0]]
    print(f"[OK] 书末索引精准重构完成：{linked}/{len(INDEX_TERMS)} 个词条已绑定定义/定理处页码跳转")
    if missed:
        print("  未匹配词条：", missed)
    # 抽查审校报告指出的重点词条锚点位置
    spot = [
        "category", "preorder_cat", "brouwer_fixed_point", "parametricity",
        "hom_functor", "representable", "yoneda_lemma", "adjoint_functor_thm",
        "adjoint_triple", "anamorphism", "beck_monadicity", "lambek_lemma",
        "fubini_coend", "ninja_yoneda", "lawvere_fixed_point", "snake_lemma",
        "bicategory", "two_category", "infinity_cat",
    ]
    print("--- 重点词条锚点落位抽检 ---")
    for s in spot:
        ok, fn, lno, tier = anchored.get(s, (False, "", 0, 9))
        print(f"  {s:<22} -> {fn}:L{lno} (tier={tier})")
    fallbacks = [
        (slug, anchored[slug], pref)
        for slug, _en, _cn, pref, _pats in INDEX_TERMS
        if anchored[slug][3] >= 2 or not anchored[slug][1].startswith(pref)
    ]
    print(f"--- 兜底/跨章落位检查 ({len(fallbacks)} 项) ---")
    for slug, (ok, fn, lno, tier), pref in fallbacks:
        print(f"  {slug:<22} pref={pref} -> {fn}:L{lno} (tier={tier})")


if __name__ == "__main__":
    main()
