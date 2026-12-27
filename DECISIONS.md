# Registro delle decisioni metodologiche

| Data | Task | Decisione | Motivazione |
|------|------|-----------|-------------|
| 2026-12-27 | 1.2.1 | WSL2 Ubuntu 24.04 LTS e Micromamba | Compatibilità Linux e continuità del workflow Windows. |
| 2026-12-27 | 1.2.2 | Dimensionamento preliminare di 200–250 GiB, senza modifica della RAM WSL | Margine per archivi, FASTQ, scratch, riferimenti e interattoma. |
| 2026-12-27 | 1.2.3 | Repository Windows unico e dati su filesystem Linux nativo | Interoperabilità, prestazioni I/O e separazione dei dati. |
| 2026-12-27 | 1.2.4 | Tre ambienti separati, priorità stretta dei canali, YAML, lock espliciti e SHA-256 | Isolamento delle dipendenze, riproducibilità e integrità. |
| 2026-12-27 | 1.2.4 | Registri TSV e protezione Git dei dati riservati | Tracciabilità e prevenzione della pubblicazione accidentale. |
| 2026-12-27 | 1.3.1–1.3.4 | Separare manifest campioni e run, collegamento GSM con SRR come chiave tecnica; validare sulle fonti primarie e conservare snapshot/checksum | Evitare duplicazione di repliche biologiche, rendere la riconciliazione riproducibile. |
| 2026-12-27 | 1.3.3 | Dichiarare la direzionalità da protocollo; orientamento effettivo da verificare quando autorizzato | Nessun flag definitivo deciso dai soli nomi di kit. |
| 2026-12-27 | 1.3.5 | Documentare proxy di sequenziamento unico, batch preparazione NA; base design appaiato identificabile, senza covariata batch arbitraria | Rango 5/5, df 3, contrasto stimabile condizionatamente all'assenza di confondimento non misurato; sospendere in caso di confondimento completo accertato. |
