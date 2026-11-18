# Contrast & Catheter Simulator（造影・カテーテルシミュレーター）v0.2

Blender 5.2 LTS 用アドオン（Extension 形式）。造影CT / 造影MRI の造影剤動態と、カテーテルからの選択的造影（アンギオ）を 3D で可視化する教育用ツール。

> 教育・可視化用の近似モデルです。臨床判断には使えません。数値は施設の実測で較正してから使ってください。

## v0.2 の精密版モデル
- 血管: Z-Anatomy の血管カーブ 1,842 本（動脈 1,167・静脈 461・肺動脈 98・肺静脈 91・門脈系 24）
- 骨: BoneSim（骨透かしシミュレーター）と同じ `skeleton.glb`（BodyParts3D 由来）を同梱し、血管を骨ごとに位置合わせ
- 臓器: BodyParts3D の肝・脾・膵・胃・両腎・脳。心腔は Z-Anatomy のメッシュ
- データの作り直し: `tools/build_precise_network.py`（開発用。入力データの場所はスクリプト冒頭）
- 出典とライセンス: `data/LICENSE-ASSETS.md`

## 導入
1. 編集 → プリファレンス → エクステンション → 右上メニュー →「ディスクからインストール」で `contrast_sim-0.2.0.zip` を選ぶ
2. 3D ビューで N キー →「造影Sim」タブ →「シーンを構築」

## 構成
| ファイル | 役割 | bpy |
| --- | --- | --- |
| pk_model.py | 全身の造影剤動態（PBPK コンパートメント）、CT 値・MRI 信号への変換 | 不要 |
| network.py | 血管グラフ上の輸送、選択的動注・逆流、カテーテル経路 | 不要 |
| vessel_data.py | 血管データの読み込み（精密版 JSON 優先、簡易版 vessel_data_simple.py は予備） | 不要 |
| shading.py | LUT 画像、マテリアル（カラー / CT・MRI 白黒 / X線・DSA）、表示切替 | 必要 |
| gn_vessel.py | Geometry Nodes（中心線→管、層流の粒子） | 必要 |
| sim.py | パラメータ → 再計算 → LUT 更新 | 必要 |
| catheter.py | 先端ハンドルのスナップと経路生成 | 必要 |
| scene_build.py / props.py / ops.py / ui.py | シーン構築・設定値・ボタン・パネル | 必要 |

## しくみ（要点）
- パラメータ変更時だけ再計算（造影CT 約 30 ms）し、血管ごとの時間–濃度曲線を LUT 画像（2048×256 float）に書く
- シェーダーと Geometry Nodes は `LUT[行, 時刻 − t_local]` を読むだけ。時刻はドライバー `frame * fpsb / fps * ts`
- t_local（セグメント始点からの到達時間）は GN がカーブ長 ÷ 流速で計算 → 血管を編集しても追従
- 座標系は BodyParts3D と同じ（m, +X 患者左, +Y 背側, +Z 頭側）

## 血管の編集・追加
- 形の修正: CS_Vessels を編集モードで動かし「血管の編集を反映」
- 追加・削除: 精密版は tools/build_precise_network.py で JSON を作り直す（簡易版は vessel_data_simple.py）

## ライセンス
- プログラム: GPL-3.0-or-later（bpy を使うため）
- 血管データ: CC BY-SA 4.0（Z-Anatomy 由来） / 骨・臓器: CC BY-SA 2.1 JP（BodyParts3D 由来）
- 詳細と出典表示: `data/LICENSE-ASSETS.md`。配布時はこの表示を必ず残すこと
