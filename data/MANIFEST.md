# Daily industry returns

**VERIFIED 2026-12-31.** Kenneth R. French Data Library, [49 Industry Portfolios](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/Data_Library/det_49_ind_port.html), [daily CSV archive](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/49_Industry_Portfolios_Daily_CSV.zip). The archive identifies the 202610 CRSP database. The download URL rolls forward. The hashes below identify the local vintage.

The committed file is a gzip copy of the staged `ff49_daily_2000_2026.csv`. Its 6,748 observations run from 2000-01-03 through 2026-10-30, inclusive. The 50 columns are `date` (YYYYMMDD) and the 49 industry series in source order. The header is excluded from the row count.

I checked the column labels, each date and all 330,652 values against the archive's “Average Value Weighted Returns -- Daily” section using decimal arithmetic. Multiplying each staged decimal return by 100 reproduces the source percentage. Neither missing code (−99.99 or −999 in source units) occurs in the interval. No imputation or date padding was applied. The final year is partial.

| Artifact | SHA-256 |
|---|---|
| Source ZIP, checked locally as `regarima-ff49.zip` | `40f34cf571d1f6ae4aed9474ef4445adfdd06a34f6bd826b5830853d50d68353` |
| Source member `49_Industry_Portfolios_Daily.csv` | `f799b441c3ebc079efe6446ed32cd786647af8d7452a226171d230ac9192cfda` |
| Staged CSV and decompressed committed file | `b33bf9a4eca813beae2462d85c132370d05588fb1cd495fec8c0e0e8a5021951` |
| [Committed CSV.gz](ff49_daily_2000_2026.csv.gz) | `b49ece100f727e68ee07029f38b2f64ea13e00c22c0b0a2ea870cb7afeb3b7ca` |

The data retain their original attribution and terms. The repository's software license applies to the code.
