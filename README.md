# SSVEP 三分類測試（尚未接車）

| 檔案 | 用途 |
|---|---|
| `eeg_stream.py` | LSL 接收器（rolling buffer）＋ 列出 stream / 即時訊號品質監看 |
| `ssvep_test.py` | 閃爍 GUI ＋ 即時 CCA 分類 ＋ 提示式測試與準確率分析 |
| `recordings/` | 每次測試存下的原始 epoch（`.npz`） |

## 安裝
```bash
uv venv .venv --python 3.13
source .venv/bin/activate          # Windows: .venv\Scripts\Activate.ps1
uv pip install -r requirements.txt
```

## 指令
```bash
python eeg_stream.py --list                          # 列出網路上的 LSL stream
python eeg_stream.py --monitor --stream Cygnus       # 每個 channel 的 std + alpha 功率（閉眼測試）
python ssvep_test.py --mock-eeg                      # 假資料：滑鼠移到方塊上 = 「看」那個方塊
python ssvep_test.py --stream Cygnus --fullscreen --rest --reps 8
python ssvep_test.py --analyze recordings/ssvep_XXXX.npz
```
GUI 按鍵：`SPACE` 開始提示測試、`F` 切換全螢幕、`ESC` 離開。
常用參數：`--channels 0,1,...`（預設用全部）、`--freqs 左,前,右`（預設 `12,10,15`）、`--window 2.0`、`--trial 4`。

## 驗證流程
1. **Mac 上用 mock**：`--mock-eeg` 跑一次 SPACE 測試，準確率應接近 100%，代表程式本身沒問題。
2. **接上真的 EEG**：電極放後腦（O1, Oz, O2, POz, PO3, PO4, PO7, PO8）。
   - `eeg_stream.py --list`：確認看得到 Cygnus。
   - `eeg_stream.py --monitor --stream Cygnus`：確認沒有 FLAT/NOISY；**閉眼時 alpha 要明顯上升**。
   - 看啟動時印出的 channel labels。如果 stream 裡有非 EEG 的 channel（例如 gyro），用 `--channels` 排除。
3. **正式錄製**：`ssvep_test.py --stream Cygnus --fullscreen --rest --reps 8`（約 4 分鐘）。
   - 2 秒 window 準確率 ≥ 80% → 可行；50–80% → 換頻率或拉長 window；約 33% → 檢查電極、channel 對應、fps。
   - 如果常被誤判成 FORWARD（10 Hz ≈ alpha），改用 `--freqs 8.57,12,15` 或 `--freqs 12,15,20` 再錄一次。
4. **模擬比賽**：用比賽時的筆電、比賽時的擺放位置再錄一次；讓不同組員也錄，選訊號最好的人上場。
5. 每次錄製都要記下受試者、頻率和條件（檔名只有時間戳）。
