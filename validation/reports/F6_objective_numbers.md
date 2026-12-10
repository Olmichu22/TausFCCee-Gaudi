# F6 · Objetivo en puntos fijos (números)

Original: `cutopt.evaluate` sobre `/nfs/cms/arqolmo/TausFCCee/Results/RhoAnalysis/BhabhaCutOpt_CLD/dumps_recoPair`. Port: `polOptimize --eval` sobre los árboles.

## Modo total

| Punto | Mitad | Máx. dif. relativa | En | σ(A_τ) original | σ(A_τ) port |
| --- | --- | ---: | --- | ---: | ---: |
| X_LEGACY | train | 2.9e-15 | n_Bhabha | 0.00317630 | 0.00317630 |
| X_LEGACY | test | 2.7e-15 | n_Bhabha | 0.00318045 | 0.00318045 |
| X_LEGACY | all | 3.7e-15 | n_Zee | 0.00318264 | 0.00318264 |
| X_BASIC | train | 4.6e-15 | n_Zee | 0.00348959 | 0.00348959 |
| X_BASIC | test | 5.6e-15 | n_Zee | 0.00350860 | 0.00350860 |
| X_BASIC | all | 7.2e-15 | n_Zee | 0.00351478 | 0.00351478 |
| best_fit_mc0.25_s1 | train | 6.1e-16 | n_Zee | 0.00319843 | 0.00319843 |
| best_fit_mc0.25_s1 | test | 7.0e-16 | n_Zee | 0.00319738 | 0.00319738 |
| best_fit_mc0.25_s1 | all | 2.0e-15 | n_Bhabha | 0.00319876 | 0.00319876 |
| best_fit_mc0.25_s2 | train | 6.6e-16 | n_Zee | 0.00321239 | 0.00321239 |
| best_fit_mc0.25_s2 | test | 7.7e-16 | n_Zee | 0.00321320 | 0.00321320 |
| best_fit_mc0.25_s2 | all | 2.2e-15 | n_Bhabha | 0.00321420 | 0.00321420 |
| best_fit_mc0.5_s1 | train | 8.3e-16 | n_Zqq | 0.00341541 | 0.00341541 |
| best_fit_mc0.5_s1 | test | 7.6e-16 | mc_Atau_Zee | 0.00341836 | 0.00341836 |
| best_fit_mc0.5_s1 | all | 6.5e-16 | n_Zee | 0.00341751 | 0.00341751 |
| best_fit_mc0.5_s2 | train | 9.6e-16 | n_Zqq | 0.00341478 | 0.00341478 |
| best_fit_mc0.5_s2 | test | 3.1e-16 | mc_Atau_Zqq | 0.00341900 | 0.00341900 |
| best_fit_mc0.5_s2 | all | 1.1e-15 | n_Zqq | 0.00341865 | 0.00341865 |
| best_fit_mc_s1 | train | 9.1e-16 | mc_Atau_Bhabha | 0.00364284 | 0.00364284 |
| best_fit_mc_s1 | test | 4.7e-16 | mc_Atau_Zee | 0.00365178 | 0.00365178 |
| best_fit_mc_s1 | all | 5.3e-16 | mc_Atau_Bhabha | 0.00364834 | 0.00364834 |
| best_fit_mc_s2 | train | 6.7e-16 | n_Zqq | 0.00363242 | 0.00363242 |
| best_fit_mc_s2 | test | 6.8e-16 | mc_Atau_Zee | 0.00363526 | 0.00363526 |
| best_fit_mc_s2 | all | 4.7e-16 | mc_Atau_Zee | 0.00363434 | 0.00363434 |
| best_fit_mc_s3 | train | 3.8e-16 | mc_Atau_Zee | 0.00356853 | 0.00356853 |
| best_fit_mc_s3 | test | 4.9e-16 | n_Zqq | 0.00356837 | 0.00356837 |
| best_fit_mc_s3 | all | 4.9e-16 | n_Zqq | 0.00356949 | 0.00356949 |
| best_fit_s1 | train | 3.1e-15 | n_Bhabha | 0.00317587 | 0.00317587 |
| best_fit_s1 | test | 4.0e-15 | n_Zee | 0.00318154 | 0.00318154 |
| best_fit_s1 | all | 3.5e-15 | n_Bhabha | 0.00318256 | 0.00318256 |
| best_fit_s2 | train | 1.2e-15 | n_Bhabha | 0.00313148 | 0.00313148 |
| best_fit_s2 | test | 2.1e-15 | n_Bhabha | 0.00313801 | 0.00313801 |
| best_fit_s2 | all | 3.0e-15 | n_Bhabha | 0.00313662 | 0.00313662 |
| best_fit_s3 | train | 2.8e-15 | n_Bhabha | 0.00317121 | 0.00317121 |
| best_fit_s3 | test | 3.7e-15 | n_Zee | 0.00317618 | 0.00317618 |
| best_fit_s3 | all | 3.6e-15 | n_Bhabha | 0.00317752 | 0.00317752 |
| best_split_fit_mc0.25_s1 | train | 1.1e-15 | n_Bhabha | 0.00325866 | 0.00325866 |
| best_split_fit_mc0.25_s1 | test | 7.4e-16 | n_Zee | 0.00325941 | 0.00325941 |
| best_split_fit_mc0.25_s1 | all | 2.5e-15 | n_Bhabha | 0.00326120 | 0.00326120 |
| best_split_fit_mc0.5_s1 | train | 5.0e-16 | n_Zqq | 0.00335892 | 0.00335892 |
| best_split_fit_mc0.5_s1 | test | 7.7e-16 | mc_Pfull | 0.00335828 | 0.00335828 |
| best_split_fit_mc0.5_s1 | all | 8.3e-16 | n_Zee | 0.00335945 | 0.00335945 |
| best_split_fit_s1 | train | 2.8e-15 | n_Bhabha | 0.00317271 | 0.00317271 |
| best_split_fit_s1 | test | 2.3e-15 | n_Zee | 0.00317900 | 0.00317900 |
| best_split_fit_s1 | all | 3.5e-15 | n_Zee | 0.00317951 | 0.00317951 |
| best_split_fit_s2 | train | 2.3e-15 | n_Bhabha | 0.00313545 | 0.00313545 |
| best_split_fit_s2 | test | 2.5e-15 | n_Bhabha | 0.00314338 | 0.00314338 |
| best_split_fit_s2 | all | 4.2e-15 | n_Zee | 0.00314163 | 0.00314163 |

## Modo split

| Punto | Mitad | Máx. dif. relativa | En | σ(A_τ) original | σ(A_τ) port |
| --- | --- | ---: | --- | ---: | ---: |
| X_LEGACY | train | 2.9e-15 | n_Bhabha | 0.00326576 | 0.00326576 |
| X_LEGACY | test | 2.7e-15 | n_Bhabha | 0.00326987 | 0.00326987 |
| X_LEGACY | all | 3.7e-15 | n_Zee | 0.00327200 | 0.00327200 |
| X_BASIC | train | 4.6e-15 | n_Zee | 0.00359150 | 0.00359150 |
| X_BASIC | test | 5.6e-15 | n_Zee | 0.00361761 | 0.00361761 |
| X_BASIC | all | 7.2e-15 | n_Zee | 0.00361945 | 0.00361945 |
| best_fit_mc0.25_s1 | train | 6.1e-16 | n_Zee | 0.00326875 | 0.00326875 |
| best_fit_mc0.25_s1 | test | 1.4e-15 | mc_Atau_Zee | 0.00326821 | 0.00326821 |
| best_fit_mc0.25_s1 | all | 2.0e-15 | n_Bhabha | 0.00326932 | 0.00326932 |
| best_fit_mc0.25_s2 | train | 6.6e-16 | n_Zee | 0.00328777 | 0.00328777 |
| best_fit_mc0.25_s2 | test | 9.6e-16 | mc_Pfull | 0.00329001 | 0.00329001 |
| best_fit_mc0.25_s2 | all | 2.2e-15 | n_Bhabha | 0.00329023 | 0.00329023 |
| best_fit_mc0.5_s1 | train | 8.3e-16 | n_Zqq | 0.00349474 | 0.00349474 |
| best_fit_mc0.5_s1 | test | 1.8e-15 | mc_Atau_Zee | 0.00349730 | 0.00349730 |
| best_fit_mc0.5_s1 | all | 1.3e-15 | mc_Atau_Zee | 0.00349660 | 0.00349660 |
| best_fit_mc0.5_s2 | train | 9.6e-16 | n_Zqq | 0.00351051 | 0.00351051 |
| best_fit_mc0.5_s2 | test | 2.1e-15 | mc_Atau_Zee | 0.00351472 | 0.00351472 |
| best_fit_mc0.5_s2 | all | 1.1e-15 | n_Zqq | 0.00351425 | 0.00351425 |
| best_fit_mc_s1 | train | 4.2e-15 | mc_Atau_Bhabha | 0.00372805 | 0.00372805 |
| best_fit_mc_s1 | test | 1.3e-15 | mc_Atau_Bhabha | 0.00373831 | 0.00373831 |
| best_fit_mc_s1 | all | 1.3e-15 | mc_Atau_Bhabha | 0.00373410 | 0.00373410 |
| best_fit_mc_s2 | train | 6.7e-16 | n_Zqq | 0.00370381 | 0.00370381 |
| best_fit_mc_s2 | test | 1.4e-15 | mc_Pfull | 0.00370642 | 0.00370642 |
| best_fit_mc_s2 | all | 5.8e-16 | mc_Pfull | 0.00370553 | 0.00370553 |
| best_fit_mc_s3 | train | 5.5e-16 | mc_Pfull | 0.00363906 | 0.00363906 |
| best_fit_mc_s3 | test | 6.2e-16 | mc_Atau_Bhabha | 0.00363902 | 0.00363902 |
| best_fit_mc_s3 | all | 1.1e-15 | mc_Atau_Zee | 0.00364000 | 0.00364000 |
| best_fit_s1 | train | 3.1e-15 | n_Bhabha | 0.00326831 | 0.00326831 |
| best_fit_s1 | test | 4.0e-15 | n_Zee | 0.00327285 | 0.00327285 |
| best_fit_s1 | all | 3.5e-15 | n_Bhabha | 0.00327433 | 0.00327433 |
| best_fit_s2 | train | 1.2e-15 | n_Bhabha | 0.00319606 | 0.00319606 |
| best_fit_s2 | test | 2.1e-15 | n_Bhabha | 0.00320304 | 0.00320304 |
| best_fit_s2 | all | 3.0e-15 | n_Bhabha | 0.00320125 | 0.00320125 |
| best_fit_s3 | train | 2.8e-15 | n_Bhabha | 0.00326080 | 0.00326080 |
| best_fit_s3 | test | 3.7e-15 | n_Zee | 0.00326470 | 0.00326470 |
| best_fit_s3 | all | 3.6e-15 | n_Bhabha | 0.00326661 | 0.00326661 |
| best_split_fit_mc0.25_s1 | train | 1.1e-15 | n_Bhabha | 0.00335554 | 0.00335554 |
| best_split_fit_mc0.25_s1 | test | 8.0e-16 | mc_Atau_Zee | 0.00335652 | 0.00335652 |
| best_split_fit_mc0.25_s1 | all | 2.5e-15 | n_Bhabha | 0.00335802 | 0.00335802 |
| best_split_fit_mc0.5_s1 | train | 5.0e-16 | n_Zqq | 0.00344221 | 0.00344221 |
| best_split_fit_mc0.5_s1 | test | 1.2e-15 | mc_Atau_Bhabha | 0.00344185 | 0.00344185 |
| best_split_fit_mc0.5_s1 | all | 8.3e-16 | n_Zee | 0.00344275 | 0.00344275 |
| best_split_fit_s1 | train | 2.8e-15 | n_Bhabha | 0.00326198 | 0.00326198 |
| best_split_fit_s1 | test | 2.3e-15 | n_Zee | 0.00326704 | 0.00326704 |
| best_split_fit_s1 | all | 3.5e-15 | n_Zee | 0.00326816 | 0.00326816 |
| best_split_fit_s2 | train | 2.3e-15 | n_Bhabha | 0.00321189 | 0.00321189 |
| best_split_fit_s2 | test | 2.5e-15 | n_Bhabha | 0.00321871 | 0.00321871 |
| best_split_fit_s2 | all | 4.2e-15 | n_Zee | 0.00321736 | 0.00321736 |

## Peor diferencia relativa por magnitud

| Magnitud | Máx. dif. relativa |
| --- | ---: |
| sigma_Atau | 6.0e-16 |
| sigma_Ae | 6.1e-16 |
| mc_Atau | 8.8e-16 |
| mc_Ae | 8.3e-16 |
| sigma_Pfull | 1.1e-15 |
| mc_Pfull | 2.1e-15 |
| n_sig | 1.6e-16 |
| n_mig | 2.1e-16 |
| n_Bhabha | 3.6e-15 |
| n_Bhabha_raw | 0.0e+00 |
| n_Zqq | 1.8e-15 |
| n_Zee | 7.2e-15 |
| mc_Atau_Bhabha | 4.2e-15 |
| mc_Atau_Zqq | 9.0e-16 |
| mc_Atau_Zee | 2.1e-15 |
