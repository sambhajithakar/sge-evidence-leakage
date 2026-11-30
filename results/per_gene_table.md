### F1: sequence/physicochemical features

| Gene | n | LoF | Residues | AUROC random | AUROC residue-grouped | AUROC block | Inflation (95% CI) | AlphaMissense zero-shot |
|---|---|---|---|---|---|---|---|---|
| BAP1 | 4028 | 879 | 720 | 0.894 | 0.863 | 0.680 | +0.031 (0.019 to 0.041) | 0.849 |
| BARD1 | 4013 | 532 | 703 | 0.920 | 0.865 | 0.735 | +0.055 (0.042 to 0.073) | 0.935 |
| BRCA1 | 1697 | 401 | 326 | 0.891 | 0.801 | 0.614 | +0.090 (0.074 to 0.140) | 0.908 |
| BRCA2 | 3970 | 542 | 697 | 0.838 | 0.786 | 0.654 | +0.053 (0.032 to 0.066) | 0.845 |
| RAD51C | 2143 | 588 | 375 | 0.881 | 0.817 | 0.704 | +0.064 (0.048 to 0.090) | 0.924 |
| TP53 | 847 | 548 | 182 | 0.877 | 0.769 | 0.594 | +0.108 (0.063 to 0.158) | 0.944 |

### F2: F1 + AlphaMissense score

| Gene | n | LoF | Residues | AUROC random | AUROC residue-grouped | AUROC block | Inflation (95% CI) | AlphaMissense zero-shot |
|---|---|---|---|---|---|---|---|---|
| BAP1 | 4028 | 879 | 720 | 0.906 | 0.891 | 0.825 | +0.015 (0.008 to 0.026) | 0.849 |
| BARD1 | 4013 | 532 | 703 | 0.956 | 0.944 | 0.929 | +0.011 (0.008 to 0.017) | 0.935 |
| BRCA1 | 1697 | 401 | 326 | 0.940 | 0.917 | 0.884 | +0.023 (0.007 to 0.046) | 0.908 |
| BRCA2 | 3970 | 542 | 697 | 0.882 | 0.866 | 0.818 | +0.017 (0.003 to 0.020) | 0.845 |
| RAD51C | 2143 | 588 | 375 | 0.947 | 0.937 | 0.919 | +0.010 (0.002 to 0.021) | 0.924 |
| TP53 | 847 | 548 | 182 | 0.955 | 0.938 | 0.922 | +0.016 (0.008 to 0.035) | 0.944 |

Inflation = AUROC(random split) - AUROC(residue-grouped split); 95% CI from 1,000 residue-cluster bootstrap resamples.
