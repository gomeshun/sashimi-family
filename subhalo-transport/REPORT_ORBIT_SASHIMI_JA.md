# 独立軌道応答によるサブハロー分布と SASHIMI-C の比較

2026-12-03 / subhalo-transport 0.5.0

## 1. 得られた結論

平均質量損失則は各モデル固有のまま、独立に実装した軌道応答から作る分布を全空間で周辺化し、native SASHIMI-C と比較した。今回の降着範囲と軌道priorでは、subhalo mass function（SHMF）の概形は近く、独自モデルの累積個数は最終質量の閾値 (10^6,10^7,10^8,10^9 M_\odot) に対してそれぞれ約9%、14%、21%、30%少ない。

一方、(V_{\max}\)–(r_{\max}\) の同時分布には系統差がある。(m\ge10^6 M_\odot) の個数をそれぞれ1に規格化した2次元分布の total variation は0.193。独自モデルの残存質量と生存重みを固定し、構造応答だけをSASHIMIと同じ経験式に置き換える診断では0.0794へ下がる。この結果は、質量損失に加えて、残存質量から内部構造を決める処方が差の大きな要因であることを示す。

今回のモデル間比較は、実際の宇宙の分布に対する精度保証とは別の検証である。また、軌道応答表から空間分布を復元する際には軌道位相の補間誤差が残った。全空間で周辺化した内部量の比較と、(R<R_{\rm vir}) の選択を含む空間分布の精度は、以下で明確に区別する。

主な計算記録は `results/orbit_sashimi/comparison/summary.json`、数値収束は `results/orbit_sashimi/numerical_controls/summary.json`、直接積分との照合は `results/orbit_sashimi/validation/direct_audit_summary.json` に保存した。

## 2. 共通にした入力と比較範囲

| 項目 | 設定 |
|---|---|
| 宇宙論 | flat ΛCDM、Ωm=0.315、Ωb=0.049、h=0.674 |
| 観測時刻 | z=0 |
| ホスト | M200(z=0)=10^12 Msun、同じCorrea質量成長史とNFWパラメータ |
| 降着質量の座標 | M200,acc=10^6–10^10 Msun |
| 降着赤方偏移 | zacc=0.2–4 |
| 進化する初期束縛質量 | 上記M200から変換したMvir,acc |
| concentration | 同じ平均関係、σlog10c=0.128、Hermite3点 |
| source | 同じEPS処方と正値の離散化規約 |
| 階層 | 今回は直接降着population。再帰的boost計算は含めない |
| 観測量 | 最終束縛質量、有限の残存プロファイルの実際のVmaxとrmax |
| 空間選択 | 主比較は生存対象の全位置・全速度を積分 |

これは上記の降着範囲から生まれる**部分集団**の比較である。より最近の降着、z>4の降着、地球質量までのsource、バリオンを含む銀河、host-to-host scatterは、この数値表の対象範囲と区別される。

独自実装のsourceは `accretion_source()` で生成する。この関数はEPSと初期プロファイルを計算し、降着後の平均質量損失方程式を呼び出さない。SASHIMIとの初期質量・半径・密度・重みの照合誤差はおよそ10^-15。軌道応答の入力には、native SASHIMIが出力した進化後質量・Vmax・rmaxを使用しない。

主sourceはΔz=0.1、質量128点、concentration3点、共通領域の14,976セル。細分化したsourceはΔz=0.05、質量256点、59,136セル。各セルは期待個数を表すため、整数の実現数やPoisson標本として解釈しない。

軌道は降着時にR=Rvir、速さVvirとして、

\[
v_t=\eta V_{\rm vir},\qquad
v_r=-\sqrt{1-\eta^2}\,V_{\rm vir},\qquad
p(\eta)=6\eta(1-\eta)
\]

を採用した。これは明示的な比較用priorである。実際の降着軌道にはホスト質量、質量比、エネルギーと角運動量の相関があるため、このpriorに基づく一致を普遍的な較正と解釈する際には追加検証が必要となる。[3]

## 3. 物理モデルの相違

独自コードは、成長する球対称NFWホスト中の軌道、Chandrasekhar dynamical friction、潮汐半径に基づく剥離、tidal-memoryによる加熱、第一近似のenergy-shell応答を積分する。合体・密度低下によるdisruption・解像度以下への移行を別の終状態として記録する。数値依存はNumPy/SciPyである。

採用した代表的パラメータは、剥離効率3、加熱効率5.3、Coulomb log1.3、adiabatic index1.5、合体半径0.01Rvir、disruption密度比10^-3、最小残存質量比10^-6。これは前段で実装した独自モデルの設定を維持したもので、今回のSASHIMI一致を目的とするフィットは行っていない。

SASHIMI-Cは、較正された平均質量損失則

\[
\dot m=-A(M,z)\frac{m}{\tau_{\rm dyn}}\left(\frac mM\right)^{\zeta(M,z)}
\]

と経験的な構造trackを用いる。[1,2] 比較に使ったnativeコードはcommit `7a42a167fdbb91ad92a32285ce6de97280f34fc5` に固定し、source hashを検査した。今回のnative設定は`ct_th=0`であり、旧来の0.77に変更しても、この選択集団の生存個数は変わらない。native計算には個別軌道に基づく明示的なdynamical friction／中心合体項がない。

空間を周辺化して

\[
g(m,q,t)=\int f(\boldsymbol r,\boldsymbol v,m,q,t)\,d^3r\,d^3v
\]

としても、得られる輸送式には

\[
\partial_t g=-\partial_m\{g\langle\dot m\mid m,q,t\rangle\}
-\nabla_q\cdot\{g\langle\dot q\mid m,q,t\rangle\}
+S-g\langle\Gamma\mid m,q,t\rangle
\]

という条件付き平均が現れる。この平均は、生存した軌道、降着時刻、内部構造、加熱履歴の相関を含む。したがって空間周辺化後の近似的一致は、異なるclosure同士の検証結果である。SASHIMIの平均損失係数との同一性を仮定する操作ではない。詳細な導出は `docs/orbit_sashimi_marginalization.md` に収録した。

## 4. SHMFの実測比較

以下は1ホスト当たりの期待個数。各閾値はそれぞれのモデルが予測する最終束縛質量に適用した。

| 最終質量の閾値 | SASHIMI-C | 独自軌道モデル | 独自/SASHIMI |
|---|---:|---:|---:|
| 全生存対象 | 11,380.322 | 10,752.859 | 0.9449 |
| 10^4 Msun | 11,344.061 | 9,446.403 | 0.8327 |
| 10^5 Msun | 8,081.125 | 6,857.004 | 0.8485 |
| 10^6 Msun | 2,294.151 | 2,092.973 | 0.9123 |
| 10^7 Msun | 316.823 | 271.059 | 0.8556 |
| 10^8 Msun | 43.388 | 34.217 | 0.7886 |
| 10^9 Msun | 3.954 | 2.779 | 0.7029 |

総残存質量はSASHIMIの3.35797×10^10 Msunに対し、独自モデルは2.70344×10^10 Msunで、約19.5%小さい。

個数の規格化と形は分けて評価した。m≥10^6 Msunに限ってそれぞれ規格化すると、0.25dex幅のSHMFのtotal variationは0.0117、ビンを使わない重み付き累積分布のKS距離は0.0166。したがって、この範囲では全体の個数差に比べ、規格化した質量分布の形の差が小さい。高質量側の差は増加するが、期待個数が数個程度の領域にはsource離散化と合体境界の感度も残る。

降着下限10^6 Msunより小さい最終質量では、強く剥離された残骸の裾を比較している。独自モデルはより小さな質量へ流れる成分を持ち、全最終質量での質量分布のshape TVは0.134となる。低質量側へ同じ精度で一致を拡張する根拠は、今回の結果からは得られていない。

![全質量のSHMF比較](figures/orbit_sashimi/all_mass/mass_function.png)

![最終質量10^6 Msun以上のSHMF比較](figures/orbit_sashimi/resolved/mass_function.png)

## 5. Vmax–rmax mapと内部構造の差

両軸をlog10とし、Vmaxは0.12dex、rmaxは0.15dexの共通ビンを使用した。絶対個数密度と、それぞれ生存個数で規格化したshapeを別に表示する。underflow/overflowも集計し、主選択では図の外に残る個数は0だった。

\[
D_{\rm TV}=\frac12\sum_{ij}|P_{ij}^{\rm orbit}-P_{ij}^{\rm SASHIMI}|
\]

はm≥10^6 Msunで0.1934、全最終質量で0.2637。前者は選択後の**規格化した2次元分布**の差であり、全サブハローの19.3%を破壊したという意味とは異なる。

![Vmax–rmax比較](figures/orbit_sashimi/resolved/vmax_rmax.png)

0.5dex幅の同じ最終質量binで比較すると、独自モデルのVmax中央値は約7–9%高い。rmax中央値の差は主に数%、10^6 Msun付近では約+6%。2次元mapの差は、平均的なridgeの移動に加え、散らばりとVmax–rmaxの相関にも現れる。

原因を分離するため、独自モデルが与えた質量m、降着質量macc、生存重みを固定し、f=m/maccに対して

\[
\frac{V_{\max}}{V_{\max,a}}
=\frac{2^{0.4} f^{0.3}}{(1+f)^{0.4}},\qquad
\frac{r_{\max}}{r_{\max,a}}
=2^{-0.3} f^{0.4}(1+f)^{0.3}
\]

というSASHIMI側の構造trackを適用した。最後に有限のNFW残存プロファイルの実際のピークへ変換した。この診断ではSHMFと生存数は完全に同じであり、2次元shape TVは0.1934から0.0794へ下がる。TVは要因に対して線形加算できる量ではないため、減少率をそのまま原因の割合と解釈しない。大きな変化は、独自のshell応答と経験的構造trackの違いが主な寄与の一つであることを示す。

![同じ最終質量での構造比較](figures/orbit_sashimi/resolved/structure_at_fixed_mass.png)

独自shellモデルは、初期shellごとの加熱と外側からの質量除去を扱う近似である。NFW形状を保ちながら一つの残存質量比から構造を再指定する経験式とは、中心密度の変化・加熱の半径依存・履歴依存が異なる。今回の診断はこの差を検出している。どちらの構造応答が実際のサブハローに近いかを判断するには、独立したN-bodyデータによる検証が必要になる。

## 6. 物理を一つずつ変えた診断

source、host、応答grid、補間法を同じにし、モデルの項を切り替えた。

| 計算 | N(m≥10^6 Msun) | 主モデルとの比 | SASHIMIとの2D shape TV |
|---|---:|---:|---:|
| 独自モデルの全項 | 2,092.973 | 1.0000 | 0.1934 |
| dynamical frictionを切る | 2,093.726 | 1.00036 | 0.1932 |
| tidal heatingを切る | 3,643.881 | 1.7410 | 0.4092 |
| 軌道モデルの質量＋経験的構造track | 2,092.973 | 1.0000 | 0.0794 |

この選択範囲の個数に対しては潮汐加熱の影響が大きい。加熱を切るとm≥10^6 Msunの数は74%増え、SASHIMIの数を上回る。力学的摩擦の影響は低質量の個数では小さく、高質量側で相対的に増す。合体sink自体には、摩擦以外にも中心へ入る軌道と境界定義が寄与するため、合体個数をすべて摩擦による減少と見なすことはできない。

全降着個数11,380.322に対する終状態は以下だった。

| 終状態 | 期待個数 | 降着個数に対する割合 |
|---|---:|---:|
| 生存 | 10,752.859 | 94.4864% |
| 中心合体 | 392.595 | 3.4498% |
| 潮汐disruption | 234.868 | 2.0638% |
| 解像度以下 | 0 | 0% |

数の総和はsourceの総数に相対約2×10^-14で一致する。最終質量cutで除いた個数と、物理的なsinkの個数は別の台帳で集計した。

軌道priorをBeta(2,3)とBeta(3,2)へ変更する再重み付けでは、N(m≥10^6 Msun)はそれぞれ1,497.625と2,688.321となった。主値に対して約±28%。この感度は、今回の約1割の一致を普遍的な予測と見なす前に、降着軌道分布を実測・シミュレーションに基づいて制約する必要があることを示す。

## 7. 数値手法と検証

### 7.1 応答を分布として再利用する方法

球対称hostの下で、応答を(zacc, cacc, μacc, η)に条件付けた。μaccはMvir,acc/Mvir,host(zacc)。主bankは赤方偏移9点、concentration7点、質量比4点、円軌道度5点、計1,260個の代表条件を直接積分する。DFを切った同一z,c,ηでは質量と半径の相似則を利用し、DFの質量依存はμ軸に残す。

ホストは成長するため、同じage応答を異なる降着時刻へ移動する操作を避け、zaccごとに実際のホスト履歴を使う。

sourceセルの重みをw_a、条件付き応答の重みをα_akとすると、観測量の期待値は

\[
\langle O\rangle=\sum_a w_a\sum_k\alpha_{ak}s_{ak}O(y_{ak})
\]

で求まる。オンラインで実現されたサブハローを一体ずつ積分する過程は不要となり、固定したsource座標と物理モデルでは、ヒストグラム生成を疎行列BによるBwにまとめられる。

今回の比較には、同じsource・η・終状態内でlog観測量を補間するtransport方式を採用した。正値corner mixtureと、質量・半径の一次モーメントを保存するmoment方式も残した。採用判断はSASHIMIへの近さではなく、独立に積分した検証用軌道への近さに基づく。実際、transportを採用するとSASHIMIとの個数差は少し広がる。

異なるconcentration間でVmaxとrmaxの初期比を独立に混合すると、一部でVmax²rmax/G>mとなる問題を検出した。そこで各応答のプロファイルを質量と長さで相似変換し、ピーク内部質量比を保持する基底へ修正した。現行出力は全成分でVmax²rmax/G≤mを浮動小数点精度で満たす。累積SHMFも希少な高質量側から加算し、巨大な数同士の差による空の裾の丸め誤差を解消した。

### 7.2 応答gridとsourceの細分化

| 数値変更 | N≥10^6 Msunの変化 | N≥10^8 Msunの変化 | 2D shape TV、m≥10^6 |
|---|---:|---:|---:|
| 360応答→1,260応答、transport同士 | 約0.27% | 約1.24% | 0.0209 |
| source14,976→59,136セル、同じbank | 約0.19% | 約1.01% | 0.00837 |
| native SASHIMI source細分化 | 約2.15% | 約3.11% | 0.0228 |

表のTVは数値変更前後の分布距離。モデル間の0.193より小さい。これらは有限の細分化による感度であり、誤差上限の証明ではない。nativeのN≥10^9 Msunには約6.8%のsource感度が残る。全最終質量の裾は主選択より収束が遅い。

### 7.3 検証用の直接軌道

応答表の節点から離した24状態の広い領域検証と、source重みを反映する24状態の質量層別検証を別々に実施した。後者では8個の降着質量stratumごとの総source重みを保存し、その中の代表状態を直接積分した。

refined bankのtransportについて、source重み付き局所平均の相対誤差中央値は残存質量比3.66%、Vmax0.294%、rmax1.31%。対数座標でのWasserstein距離中央値はそれぞれ0.0161、0.00167、0.00614dex。検証集団の総束縛質量の差は−0.575%、全生存数は+2.33%、N≥10^6 Msunは+0.0194%、N≥10^7 Msunは+5.42%だった。

24状態に対する結果なので、閾値を跨ぐ状態が存在するかどうかにも依存する。特定の閾値でのほぼ完全な一致を、全populationの精度や信頼区間へ読み替えない。大きなμでの合体境界や低concentrationのdisruption境界には局所誤差が残る。

ODEの許容誤差を10倍厳しくし、最大刻みを半分にした検証では、内部量の差は応答表補間の差より小さかった。例としてcoarse検証subsetの質量平均の最大差は0.0134%。今回の主要な数値課題はODE精度より応答の補間にある。

## 8. 空間分布について判明した制限

内部量が滑らかに変わっても、観測時の軌道半径は降着時刻に対して位相を巻きながら変動する。現在の赤方偏移gridと補間法は、この変動を十分に解像していない。

24状態のsource重み付き検証で、全生存対象のR<Rvirの割合は直接積分で0.6407、transportで0.8963だった。最終質量10^6 Msun以上に限ると、同じ検証入力に対する内側個数は約2.90倍となった。これは**その検証用集団における誤差**であり、全populationの真の内側割合を測定した値ではない。空間cutに対する予測の精度を認定するには十分大きな問題である。

そのため、主比較にはRvir cutを適用せず、全位置を周辺化した分布を使った。`inside_rvir`の出力は暫定的な感度診断として保存する。速度表の空間binも計算できるが、その計算速度と物理的精度は区別する。

空間分布の次の改善には、軌道位相を独立した周期座標として保持する補間、または作用・エネルギー・角運動量に条件付けた動径滞在時間分布が適している。最近降着した集団の位相相関と、長く滞在した集団の位相混合を扱い分ける必要がある。

## 9. 性能測定

測定環境はPython3.12.16、NumPy2.3.5。native比較は実行ごとに新しいSASHIMIモデルを作り、source・質量損失・構造計算を含める。主時間表はモジュールimport・図生成・ファイル保存を除く。

| 処理 | 実測時間 | 範囲 |
|---|---:|---|
| 独自応答bankを新規作成 | 251.96 s | 1,260軌道、6 workers |
| 独自sourceの新規生成 | 7.72 ms | 14,976セル |
| 既存bankへの投影＋transport | 109.66 ms | sourceは準備済み |
| 独自source生成から4分布生成まで | 124.25 ms | SHMF、V–r、半径、質量–半径 |
| observable operatorの作成 | 9.50 ms | 93,188応答成分から疎行列 |
| 準備済みoperator、全観測量 | 0.236 ms | sourceの重みだけ更新 |
| 準備済みoperator、SHMF＋V–r | 0.0985 ms | sourceの重みだけ更新 |
| SASHIMI-C、新規モデル | 42.34 ms | native、同じsource解像度相当 |
| SASHIMIにも同様のoperatorを準備 | 0.0256 ms | SHMF＋V–r、重みだけ更新 |

独自operatorは2,549行×14,976列、非ゼロ285,695要素。用意したsource座標に対する重み変更は高速である。ホスト成長史、重力・剥離・加熱の物理パラメータ、観測時刻を変更する場合は対応するbankが必要になる。

この測定では、非空間量だけを新規に一度計算する用途はSASHIMIが速い。独自手法の利点は、軌道・内部構造・sinkを含む条件付き応答を再利用し、分布を直接評価できる点にある。準備済みの独自operatorと新規SASHIMI計算だけを割り算して、一律の高速化率として扱うことは避けた。両者に同じcacheの機会を与えた測定も併記している。

## 10. 実行方法と成果物

ソフトウェア検証は196テストが成功した。ZIPを別のディレクトリへ展開した状態でも196テストが成功し、同梱bankを使う独立実行で生存個数10,752.859、総束縛質量2.70344×10^10 Msunを再現した。数の保存、物理的なピーク内部質量制約、sourceと進化後referenceの分離、独立軌道計算、疎operatorの再適用を検証している。記録は `results/orbit_sashimi/software_validation.json` に保存した。

```bash
python -m pip install -e '.[comparison,test]'
python -m pytest -q

# 独立モデルのみ。保存された独自bankを利用する。
python benchmarks/run_orbit_distribution.py \
  --bank results/orbit_sashimi/banks/refined \
  --interpolation transport --output results/my_orbital_distribution

# 共通の降着範囲でnative referenceを再生成して比較する。
python benchmarks/orbit_sashimi_reference.py \
  --config results/orbit_sashimi/reference/refined/config.json \
  --common-z-min 0.2 --output results/orbit_sashimi/reference/refined
python benchmarks/compare_orbit_sashimi.py \
  --bank results/orbit_sashimi/banks/refined/bank.json \
  --no-heating-bank results/orbit_sashimi/banks/refined_no_heating/bank.json \
  --interpolation transport --output results/my_comparison

# source・応答表・補間方式の数値感度。
python benchmarks/orbit_sashimi_convergence.py

# native計算や直接軌道検証の引数。
python benchmarks/orbit_sashimi_reference.py --help
python benchmarks/validate_orbital_response_bank.py --help
```

軌道モデル自体はGalacticusの実行ファイルや応答表を利用しない。SASHIMI-Cのnativeコードは比較用に明確に分離し、MIT licenseと固定versionを同梱している。新しい物理応答の作成には `build_response_bank()`、sourceの作成には `accretion_source()`、投影には `project_source()` を使用する。

主な成果物はコード、テスト、再現用設定、native reference、4種類の応答bank、数値検証記録、絶対個数とshapeの比較、図、および疎operator。過去の独立軌道・宇宙論的backendの比較結果も履歴として保持する。過去のSASHIMI同処方backendの10^-6水準の一致は、今回の独自軌道モデル比較とは別の結果である。

## 参考文献・実装

1. Hiroshima, Ando & Ishiyama (2018), *Modeling evolution of dark matter substructure and annihilation boost*. https://arxiv.org/abs/1803.07691
2. SASHIMI-C official repository, fixed comparison commit shown above. https://github.com/shinichiroando/sashimi-c
3. Jiang, Cole, Sawala & Frenk (2015), *Orbital parameters of infalling satellite haloes in the hierarchical ΛCDM model*. https://arxiv.org/abs/1409.1179
4. Hiroshima, Ando & Ishiyama (2022), *Semi-analytical frameworks for subhalos from the smallest to the largest scale*. https://arxiv.org/abs/2206.01358

文献4は潮汐進化モデルの選択によるsubhalo個数の差を議論する。そこでの差の大きさは背景情報として有用であり、本報告の測定値は同梱データから独立に算出した。
