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
| 2026-12-28 | 1.4 — D1 | ChEMBL 37 MoA come alternativa condizionata a DrugBank; DrugCentral complementare | Disponibilità verificata delle annotazioni, subordinatamente all'approvazione del docente. |
| 2026-12-28 | 1.4 — D2 | Nessuna espansione automatica dei complessi proteici | L'appartenenza a un complesso non dimostra un'interazione diretta con il farmaco. |
| 2026-12-28 | 1.4 — D3 | DisGeNET fonte primaria; Open Targets come alternativa condizionata | Preservare la conformità all'assignment e la coerenza delle evidenze biologiche. |
| 2026-12-28 | 1.4 — G1 | Congelamento delle annotazioni GO e della collezione Biological Process | Riproducibilità e prevenzione della selezione a posteriori. |
| 2026-12-28 | 1.4 — G2 | Ranking Wald decrescente con identificativo ENSG come criterio deterministico per le parità | Preservare la statistica originale e garantire un ordinamento riproducibile. |
| 2026-12-28 | 1.4 — G3 | Configurazione GSEA mediante clusterProfiler e fgsea secondo il protocollo consolidato, con seed 42 e verifica BH | Controllo della riproducibilità e della correzione per test multipli. |
| 2026-12-28 | 1.4 — Protocollo RNA-seq | Ensembl 116 GRCh38.p14, cDNA e ncRNA, indice Salmon con decoy genomici | Coerenza tra riferimento, annotazione e quantificazione. |
| 2026-12-28 | 1.4 — Protocollo DEA | Modello DESeq2 appaiato e criteri primari di filtraggio, significatività e selezione definiti nella scheda scientifica | Preservare l'identificabilità del contrasto ed evitare scelte guidate dai risultati. |
| 2026-12-28 | 1.4 — Protocollo STRING | STRING 12.5 physical, combined_score ≥ 700 e almeno un'evidenza sperimentale o da database non trasferita | Selezione riproducibile delle interazioni fisiche. |
| 2026-12-28 | 1.4 — Network separation | Symmetric closest primaria provvisoria e all-pairs come sensibilità, subordinatamente al docente | Definire la convenzione prima di osservare le distanze. |
| 2026-12-28 | 1.4 — Modello nullo | 1.000 repliche per farmaco, campionamento per grado esatto, seed 42 e diagnostica della variabilità | Controllare l'influenza della numerosità e della distribuzione dei gradi. |
| 2026-12-28 | Checkpoint 1 | Approvazione senza riserve bloccanti del protocollo consolidato del task 1.4 | Fattibilità verificata; dipendenze relative a licenze, completezza degli export e autorizzazioni rinviate ai rispettivi rami. |
| 2026-12-29 | 2.1 | SRA Normalized, prefetch, vdb-validate e fasterq-dump split-3 | Conservazione delle qualità originali e verifica di integrità e completezza. |
| 2026-12-29 | 2.1 | Compressione gzip lossless: livello 6 per la pilota, livello 1 e mate concorrenti per le altre run | Riduzione dei tempi senza alterazione dei dati decompressi. |
| 2026-12-29 | 2.1 | Validazione integrale dei FASTQ e audit finale mediante SHA-256 e manifest | Verifica dei conteggi, dei mate, dell'identità dei file e dell'associazione biologica. |

| 2026-12-29 | 2.2 | FastQC 0.13.0 e MultiQC 1.35 con riconciliazione dei conteggi | Verifica di tutti i 16 FASTQ e delle quattro coppie biologiche. |
| 2026-12-29 | 2.2.4 | Adapter trimming mirato e paired-end approvato in linea di principio | Adattatori rilevati nel 22,78–31,44% al punto cumulativo terminale. Parametri da approvare nel task 2.3. |
| 2026-12-29 | 2.2.4 | Nessuna esclusione di campioni o deduplicazione generalizzata | Evidenze insufficienti per giustificare tali interventi. |

| 2026-12-29 | 2.3 | Cutadapt 5.2 in ambiente bioinfo-trimming dedicato | Isolamento e riproducibilità delle dipendenze. |
| 2026-12-29 | 2.3 | Adapter trimming paired-end, overlap 5, errore 0,1, senza indel, lunghezza minima 35 bp e pair-filter any | Rimozione mirata degli adattatori e conservazione della sincronizzazione. |
| 2026-12-29 | 2.3 | Nessun trimming specifico poly-G, trimming generalizzato per qualità o deduplicazione | Evidenze insufficienti per ulteriori interventi. |
| 2026-12-29 | 2.3 | Utilizzo dei FASTQ trimmati validati nelle analisi successive | Tutti i criteri di accettazione soddisfatti; quattro coppie biologiche preservate. |

| 2026-12-29 | 2.4 — Annotazione | GTF esteso Ensembl 116 GRCh38.p14, preservando il GTF standard | Riconciliazione completa degli identificativi FASTA. |
| 2026-12-29 | 2.4 — Duplicazioni | Salmon --keepDuplicates | Preservazione degli identificativi e tracciabilità delle ambiguità intergeniche. |
| 2026-12-29 | 2.4 — Indice | Salmon 2.14.0, primary assembly decoys, k=31 | Indice validato con tutti i riferimenti attesi. |
| 2026-12-29 | Configurazione WSL2 | 10 GiB RAM e 32 GiB swap, mantenuti temporaneamente per il task 2.5 | Fattibilità computazionale sul portatile. |
| 2026-12-30 | 2.5 | Salmon 2.14.0, selective alignment, -l A, --seqBias, --gcBias e quattro thread | Configurazione uniforme e approvata per tutte le librerie. |
| 2026-12-30 | 2.5 | Mantenimento di tutti gli otto campioni, con formato ISR | Validazione positiva e conservazione delle quattro coppie biologiche. |
| 2026-12-30 | 2.5 | Mantenimento di SRR32897417 nonostante il mapping inferiore | Assenza di evidenze sufficienti per giustificare esclusioni o ulteriori interventi correttivi. |
| 2026-12-30 | 2.6.1 | Mapping tx2gene mediante GTF esteso Ensembl 116, con identificativi trascrittomici versionati e geni stabili | Copertura completa dei 669.547 trascritti quantificati. |
| 2026-12-30 | 2.6.2 | tximport 1.38.2, countsFromAbundance="no" e DESeqDataSetFromTximport | Conservazione dei conteggi stimati e delle lunghezze effettive, senza correzioni manuali. |
| 2026-12-30 | 2.6.3 | Dataset unfitted di 85.308 geni e otto campioni; disegno ~ subject + condition | Quattro coppie preservate, rango 5/5 e tre gradi di libertà residui. |
| 2026-12-30 | Checkpoint 2 | Approvazione scientifica della fase 2 da parte del PM-A | Otto quantificazioni validate, mapping completo e dataset genico pronto per la fase 3. |
| 2026-12-30 | G1 | Univocità bidirezionale Ensembl–Entrez sull'intero universo genico di riferimento e congelamento GO BP prima della DEA | Approvazione PM-A; riduzione delle ambiguità di annotazione, con perdita di copertura esplicitamente documentata. |
| 2027-01-01 | 3.1.1–3.1.2 | Validazione degli input e conferma del disegno appaiato | Quattro coppie, rango 5/5, tre gradi di libertà residui. |
| 2027-01-01 | 3.1.3 | Prefiltro sui conteggi stimati: almeno 10 in almeno quattro campioni | Mantenuti 18.924 geni su 85.308, pari al 22,18%. |
| 2027-01-01 | 3.1.4 | Conferma del protocollo Wald, BH, alpha 0,05 e gestione degli NA | Test sintetici superati; nessuna inferenza sui dati reali. |
| 2027-01-01 | 3.1 | Approvazione formale PM-A | Tutti i controlli superati, inclusi sei checksum. |
| 2027-01-01 | 3.2 | VST blind=FALSE e PCA sui 500 geni a maggiore varianza | Autorizzazione PM-A limitata all'analisi esplorativa, senza DESeq per inferenza differenziale. |
| 2027-01-02 | 3.2.1 | VST blind=FALSE su copia del dataset filtrato | Normalizzazione con lunghezze effettive; 18.924 geni e 8 campioni preservati. |
| 2027-01-02 | 3.2.2–3.2.3 | PCA sui 500 geni a maggiore varianza | PC1 38,60%, PC2 27,79%; nessuna esclusione di campioni. |
| 2027-01-02 | 3.2 | Approvazione formale PM-A | Verifiche superate, 13/13 checksum validi. |
| 2027-01-02 | 3.3 | Autorizzazione PM-A al fitting DESeq2 e al test Wald | Conferma del protocollo approvato al checkpoint 1, con shrinkage apeglm separato dalle stime originali. |
| 2027-01-02 | 3.3.1 | Fitting DESeq2 con modello appaiato e dispersioni parametriche | 18.924 modelli convergenti, nessun fallback. |
| 2027-01-02 | 3.3.2 | Wald post/pre, BH e independent filtering | 493 DEG: 136 upregulated e 357 downregulated. |
| 2027-01-02 | 3.3.3 | Shrinkage apeglm separato dalle stime originali | 18.924 stime valide; significatività primaria invariata. |
| 2027-01-02 | 3.3.4 | Validazione statistica e riconciliazione degli output | 85.308 geni riconciliati; 24/24 checksum verificati. |
| 2027-01-02 | 3.3 | Approvazione formale PM-A | Protocollo rispettato senza modifiche retrospettive. |
| 2027-01-02 | 3.4 | Autorizzazione PM-A alla sintesi e visualizzazione DEA | Volcano con LFC originali, top 20 per padj, p-value e ENSG. |
| 2027-01-02 | 3.4.1 | Volcano plot con log2FC originali e padj | 17.456 geni rappresentati, inclusi tutti i 493 DEG. |
| 2027-01-02 | 3.4.2 | Top 20 ordinati per padj, p-value ed ENSG | Ordinamento deterministico; 17 downregulated e 3 upregulated. |
| 2027-01-02 | 3.4.3 | Riconciliazione delle identita dei DEG | 136 upregulated e 357 downregulated. |
| 2027-01-02 | 3.4.4-3.4.5 | Revisione PCA e interpretazione descrittiva | Nessuna esclusione o modifica del protocollo. |
| 2027-01-02 | 3.4 | Approvazione formale PM-A | Otto artefatti verificati mediante il primo manifest SHA-256. |
| 2027-01-02 | 3.5 | Autorizzazione PM-A all'esportazione di D e R | D per padj crescente; R per Wald decrescente, includendo i test validi con padj mancante. |

| 2027-01-02 | 3.5 | Esportazione definitiva di D e R secondo il protocollo approvato | 493 DEG e 18.924 geni nel ranking, inclusi 1.468 test validi con padj mancante. |
| 2027-01-02 | 3.5 | Approvazione formale PM-A | Validazione indipendente e otto checksum verificati. |
| 2027-01-02 | Checkpoint 3 | Approvazione scientifica della fase 3 | DEA completata, D e R validati e disponibili per le fasi successive. |
