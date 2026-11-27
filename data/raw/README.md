# data/raw — INMUTABLE

Esta carpeta no se modifica nunca mediante scripts. Todo derivado se escribe en
`data/processed/`.

## Convención

Organizar según **BIDS-EEG** (Pernet et al., 2019). Estructura mínima:

```
data/raw/
├── dataset_description.json
├── participants.tsv
└── sub-01/
    └── eeg/
        ├── sub-01_task-<tarea>_eeg.<ext>
        ├── sub-01_task-<tarea>_events.tsv
        └── sub-01_task-<tarea>_channels.tsv
```

Para convertir o leer: `mne-bids` (`pip install mne-bids`).

## Procedencia

| Dataset | Origen | Fecha de descarga | Licencia |
|---------|--------|-------------------|----------|
| EEG Motor Movement/Imagery (Schalk et al., 2004; Goldberger et al., 2000), sujeto S079, R01 y R02 | PhysioNet, `eegmmidb` 1.0.0 | 2026-11-27 | ODC-By 1.0 |
| MPI-Leipzig Mind-Brain-Body, LEMON (Babayan et al., 2019), EEG de reposo preprocesado | fcon_1000.projects.nitrc.org/indi/retro/MPI_LEMON.html | pendiente | PDDL |


References
----------
Appelhoff, S., Sanderson, M., Brooks, T., Vliet, M., Quentin, R., Holdgraf, C., Chaumon, M., Mikulan, E., Tavabi, K., Höchenberger, R., Welke, D., Brunner, C., Rockhill, A., Larson, E., Gramfort, A. and Jas, M. (2019). MNE-BIDS: Organizing electrophysiological data into the BIDS format and facilitating their analysis. Journal of Open Source Software 4: (1896).https://doi.org/10.21105/joss.01896

Pernet, C. R., Appelhoff, S., Gorgolewski, K. J., Flandin, G., Phillips, C., Delorme, A., Oostenveld, R. (2019). EEG-BIDS, an extension to the brain imaging data structure for electroencephalography. Scientific Data, 6, 103.https://doi.org/10.1038/s41597-019-0104-8

Babayan, A., Erbey, M., Kumral, D., Reinelt, J. D., Reiter, A. M. F., Röbbig, J., et al. (2019). A mind-brain-body dataset of MRI, EEG, cognition, emotion, and peripheral physiology in young and old adults. *Scientific Data, 6*, 180308. https://doi.org/10.1038/sdata.2018.308

Goldberger, A. L., Amaral, L. A. N., Glass, L., Hausdorff, J. M., Ivanov, P. Ch., Mark, R. G., et al. (2000). PhysioBank, PhysioToolkit, and PhysioNet. *Circulation, 101*(23), e215–e220.

Schalk, G., McFarland, D. J., Hinterberger, T., Birbaumer, N., & Wolpaw, J. R. (2004). BCI2000: A general-purpose brain-computer interface (BCI) system. *IEEE Transactions on Biomedical Engineering, 51*(6), 1034–1043.
