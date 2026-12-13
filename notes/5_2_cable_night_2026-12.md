# 5_2 の 2-cable に対する夜間探索の記録 (2026年12月13日 17:40–21:50 UTC)

## 結論

C_{2,q}(5_2) (q = 1, -1) の 4-move による自明化は得られなかった。新しい証明書はなく、`results/` は変更していない。
以下は、探索の手法と統計、および副産物として得た群論的な事実と問題の言い換えである。

## 1. 探索

### 1.1 meet-in-the-middle (`mitm.py`, `mitm_confirm.py`)

- 前進: C_{2,±1}(5_2) の 21 交点の図式から、幅 32 の knot-level beam。各ノードは spherogram の global
  simplification (seed を記録) で整える。各子の Alexander 鍵 (9 個の 1 の冪根での |Δ|) を記録する。
- 標的: SnapPy の `HTLinkExteriors` (14 交点以下、59937 個) と、`results/` の全証明書の途中図式を合わせた 71464 個、
  および後ろ向き beam (b1) の 312288 個の鍵。ただし 14 交点の結び目は 4-move 自明性が未知なので、
  それに当たった場合は別途その証明書が要る。
- 鍵が一致した候補は、体積 (1e-4) と `is_isometric_to` で確認する。
- 実行 (q, 方式, 到達深さ, 調べた鍵の数):

  | run | q | 方式 | 深さ | 鍵の数 |
  |---|---|---|---|---|
  | f1 | 1 | 交点数のみ | 600 | 2652655 |
  | f2 | -1 | 交点数のみ | 73 | 301679 |
  | f3 | 1 | 体積の重み 0.5 | 63 | 240454 |
  | f4 | -1 | algebraic core (`algebraic.py`) の重み 1 | 40 | 177317 |
  | f5 | -1 | level simplification | 92 | 379511 |
  | f6 | -1 | 体積の重み 3 | 16 | 55790 |
  | f7 | -1 | Seifert 円の数の重み 2 | 213 | 963629 |
  | f8 | 1 | Seifert 円の数の重み 2 | 222 | 977564 |

  合計約 575 万。鍵が一致した候補 70291 個 (21 回の照合) のうち、標的と isometric なものは 0 個であった。
- beam の交点数はどの run でも 20–24 に留まり、下がらなかった。
- `seifert.py` は図式の Seifert 円の数 s を数える。s <= 3 ならば Yamada により閉 3-braid であり、
  Przytycki により 4-move 自明である。beam のノードでは常に s >= 5 であった。Seifert 円の重みを入れると分布は
  5–7 に寄ったが、3 以下には達しなかった。

### 1.2 相対探索 (`relcable.py`, `rel_search.py`)

- twist knot T_n と crossing circle c の和は Whitehead link (L5a1) である。lk(c, T_n) = 0 なので、c に沿った
  twist は Seifert framing を保ち、C_{2,q}(T_n) を C_{2,q}(T_{n'}) に移す。
- Λ = C_{2,q}(U) ∪ c ∪ m (m は c の meridian の目印) を作った。q = 1 で 17 交点、q = -1 で 15 交点である。
  SnapPy (分岐被覆のホモロジー、体積) で、c を slope (1,-2) で Dehn filling すると C_{2,q}(5_2) (体積 2.83) になり、
  slope (1,2) では C_{2,q}(6_1) と同じ不変量 (体積 3.164) になることを確かめた。
- 判定法: K = C_{2,q}(U) に c の補空間内で 4-move を施して K' を得たとする。c が K' と高々 2 点で交わる円板を
  張るならば、C_{2,q}(5_2) は 4-move 自明である。理由: c に沿った 2 回の full twist は、その円板を通る 2 本の弧に
  4 half twists を入れることであり、1 回の 4-move である。4-move の列を c に沿って twist すると、
  C_{2,q}(5_2) から twist(K') への 4-move の列になる。twist(K') は K' と 4-move 同値で、K' は K と 4-move 同値である。
  K は q = ±1 のとき自明な結び目である。同じ議論で C_{2,q}(T_{-1+4m}) もすべて 4-move 自明になる。
- `disk_bound` は、c に沿った over/under の切り替え点を、双対グラフの最短路で非交差に対にすることで、
  交点数の上界を与える。
- 結果: q = 1 (189 段、46001 図式)、q = -1 (181 段、79435 図式) のいずれでも、上界は初期値の 4 から下がらなかった。
  最良は 15 交点である。

## 2. 群論的な事実 (GAP)

G = B_4 / << σ_1^4, σ_2^4, σ_3^4 >> とし、Δ を B_4 の Garside 元、B = σ_2 σ_1 σ_3 σ_2 とする。B は、2 本ずつ束ねた
弦の交差 1 つに当たる。

- σ_3 ↦ σ_1 により、G は位数 96 の B_3 / <<σ^4>> に全射する。その核 N は指数 96 であり、N^ab = (Z/4)^2 である。
  N' は G で指数 1536 であり、N'^ab = (Z/2)^4 × Z/4 である。そこで Δ^4 は位数 2 である。特に、G で Δ^4 ≠ 1 である。
- 有限商 Q = G / N'' (位数 98304) において、次が成り立つ。
  - Δ^2 の位数は 4 である。Δ^8 は <σ_1, σ_3> に属するが、Δ^2、Δ^4、Δ^6 は属さない。
  - B の位数は 8 であり、<σ_1, σ_3> に属する B の最小の冪は B^8 である。
  - B^2 = Δ^2 σ_1^{-2} σ_3^{-2} が成り立つ。また |Z(Q)| = 4 である。
- B_3 / <<σ^4>> において、σ_1 σ_2^2 σ_1 の冪が <σ_2> に属するのは 4 乗が最初である。
- 帰結: 二重化した twist 領域の B^4 を、σ_1, σ_3 (束の中の 4-move) と σ_i^4 の共役で消すことは、braid の
  レベルではできない。これはノートの Remark 6.1 (Burau 表現の t = i での特殊化) と整合する。
  閉包を取ったときの共役や Markov 変形は考慮していないので、4-move 同値でないことは何も主張しない。

## 3. 再現方法

- `python3 mitm.py targets work/mitm` で標的を作る。
- `Q=1 WSEIF=2 python3 mitm.py fwd work/mitm TAG SEED 32 BUDGET` で前進 beam を走らせる。環境変数は
  KNOT, Q, START, WCORE, WVOL, WSEIF, LEVEL である。
- `python3 mitm_confirm.py work/mitm 600` で照合を繰り返す。結果は work/mitm/hits.txt に書かれる。
- 閉 3-braid が出た場合は work/mitm/braid3.txt に記録される。そこからの証明書の作成はまだ実装していない。
- 当たりが出た場合、`python3 mitm_cert.py work/mitm TAG NODE END OUT` で fourmove-cert/2 の証明書を作り、
  `check.py` で確認する。
- 相対探索: `python3 rel_search.py Q SEED WIDTH BUDGET OUTDIR [WSCORE]`。
