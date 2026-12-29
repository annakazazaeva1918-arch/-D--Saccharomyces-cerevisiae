<img width="1280" height="800" alt="ава2" src="https://github.com/user-attachments/assets/16154489-ae2c-4454-9bfc-3a92b4c1c928" />


# **Анализ статьи "Влияние D-лактата на дрожжи *Saccharomyces cerevisiae*"**
## **(прямая ссылка на статью https://doi.org/10.1007/s00253-023-12863-z)**

## **Резюме**

В этом репозитории будет представлен анализ статьи doi.org/10.1007/s00253-023-12863-z «Влияние D-лактата на дрожжи *Saccharomyces cerevisiae*».
***Saccharomyces cerevisiae*** (пекарские дрожжи) — это одноклеточный эукариотический модельный организм, широко используемый в производстве алкогольных напитков, хлебопечении и научных исследованиях; исследование влияния D-лактата было выбрано потому, что транскрипционный ответ дрожжей на это эндогенно продуцируемое вещество ранее оставался неизвестным, и это важно для оптимизации промышленного производства лактата и совместного культивирования с молочнокислыми бактериями.
Что такое Saccharomyces cerevisiae?

*Saccharomyces cerevisiae* — это вид одноклеточных грибов (дрожжей) из класса сахаромицетов, широко используемый в производстве алкогольных напитков, хлебопечении и научных исследованиях. В 1996 году это был первый эукариотический организм с полностью секвенированным геномом, и в настоящее время это один из наиболее изученных модельных организмов эукариотических клеток. Клетки имеют диаметр 5–10 мкм, размножаются почкованием, не патогенны для человека и легко культивируются.

<img width="700" height="460" alt="изображение" src="https://github.com/user-attachments/assets/24d47e0f-91c9-4394-8405-b8df647ee7c6" />

Внешний вид объекта исследования. Источник фотографий:https://wwwn.cdc.gov/phil/Details.aspx?pid=22980

## **Методы**

Использованные программы:
```
PuTTY;
Rstudio v.4.5.0.
```
## **Ход работы**

Для анализа статьи нам потребуются данные, которые в ней использовались или были получены в ходе работы самим автором.
Для этого мы запускаем удалённый сервер с помощью программы PuTTY. Чтобы подключиться к удалённому серверу, необходимо правильно настроить параметры для корректного подключения: в поле Hostname вводим название порта, в поле порта указываем нужный номер, выбираем тип подключения SSH. Данные для подключения можно сохранить, чтобы не вводить их повторно: в поле Saved Sessions вводим любое имя и нажимаем кнопку «Save». При следующем использовании приложения можно будет просто выбрать сохранённое имя и нажать «Load».

<img width="588" height="534" alt="порт" src="https://github.com/user-attachments/assets/5c5eadd2-b75a-4eec-977b-968f3bee561e" />


скачиваем файлы, используя команду 

```
nano accessions.txt
```
```
SRR24466389
SRR24466390
SRR24466391
SRR24466377
SRR24466378
SRR24466379
```

Далее, используя эту команду мы загружаем и конвертируем данных секвенирования в PuTTY

```
for acc in $(cat accessions.txt); do fasterq-dump -A --threads 2 --progress "$acc"; done
```
Пока данные загружаются, можно проверить их качество, в программе Rstudio, с помощью следующего скрипта:

```
read.xlsx("Rt4.xlsx", sheet = 2) — загрузка данных из второго листа Excel-файла Rt4.xlsx в объект test_table.
```
<img width="1920" height="1080" alt="Снимок экрана (62)" src="https://github.com/user-attachments/assets/bab524b9-a527-45b7-bd0b-175e6abd53dd" />

```
str(test_table) — вывод структуры таблицы: типы столбцов, количество наблюдений и переменных.
```
<img width="1468" height="972" alt="Снимок экрана (63)" src="https://github.com/user-attachments/assets/eee28690-8a0f-4d75-91de-aa610559307a" />



```
hist(test_table$OD600_final) — построение гистограммы распределения значений переменной OD600_final.
```
<img width="1920" height="1080" alt="Снимок экрана 65" src="https://github.com/user-attachments/assets/a0a5f01a-edb6-460c-8fb2-b81d97f0805b" />

```
shapiro.test(test_table$OD600_final) — проверка нормальности распределения OD600_final с помощью теста Шапиро–Уилка (H₀: данные распределены нормально).
```
```
Shapiro-Wilk normality test

data:  test_table$OD600_final
W = 0.98397, p-value = 0.7048
```
<img width="665" height="498" alt="Снимок экрана (82 1)" src="https://github.com/user-attachments/assets/2c374703-0a46-41fc-9994-8b3ba9aa77f3" />

Активность глутатион-S-трансферазы (GST) в трёх экспериментальных группах: Control, DLA4500 и DLS4500.

На графике представлено распределение активности GST (в условных единицах, a.u.) в виде boxplot с указанием медианы, межквартильного размаха и размаха (усов). По оси X — экспериментальные группы, по оси Y — активность GST.

Результаты:
```
Control (фиолетовый): медиана ~0,13 a.u., IQR примерно 0,10–0,17, размах ~0,06–0,17.

DLA4500 (зелёный): медиана ~0,06 a.u., IQR ~0,02–0,09, размах ~0,00–0,14 — заметное снижение активности по сравнению с контролем.

DLS4500 (красный): медиана ~0,12 a.u., IQR ~0,08–0,14, размах ~0,04–0,18 — близко к контролю.
```
Статистические сравнения (указаны p-value над скобками):
```
Control vs DLA4500: p = 0,062

Control vs DLS4500: p = 0,383

DLA4500 vs DLS4500: p = 0,130
```
Вывод: наблюдается тенденция к снижению активности GST в группе DLA4500 по сравнению с контролем, однако различия не достигают уровня статистической значимости (p > 0,05). Группа DLS4500 не отличается от контроля. Различия между DLA4500 и DLS4500 также статистически незначимы.

## **После того как мы проверили качество данных можно приступить к самому выравниванию чтений на референс**

```
# download reference / скачиваем референс
wget https://ftp.ensembl.org/pub/release-108/gtf/saccharomyces_cerevisiae/Saccharomyces_cerevisiae.R64-1-1.108.gtf.gz
wget https://ftp.ensembl.org/pub/release-108/fasta/saccharomyces_cerevisiae/dna/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz
# unpack archives / распаковываем архивы
gunzip Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz
gunzip Saccharomyces_cerevisiae.R64-1-1.108.gtf.gz
## hisat: build index and prepare splice file / создаём индекс и готовим файл с данными сплайсинга в hisat2
hisat2-build Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa yeast_index
hisat2_extract_splice_sites.py Saccharomyces_cerevisiae.R64-1-1.108.gtf > yeast_splice_sites.txt
## hisat: align & samtools: make sorted bam / выравниваем с помощью hisat2 и сортируем bam-файл с помощью samtools
for sample in `ls *_1.fastq`; do base=$(basename $sample "_1.fastq"); \
hisat2 -x yeast_index --known-splicesite-infile yeast_splice_sites.txt -p 8 \
-1 ${base}_1.fastq -2 ${base}_2.fastq | samtools view --threads 2 -bS | samtools sort --threads 2 -o $base.bam; done
```

Затем вводим следующие команды, в результате которых создаётся файл allSamples.featureCounts.txt, в котором строки соответствуют генам, столбцы — образцам, а значения — количеству ридов. Этот файл можно напрямую использовать для последующего дифференциального анализа экспрессии в R.

```
# export
export PATH=$PATH:/media/secondary/apps/subread-2.0.4-Linux-x86_64/bin
## featureCounts: quantify
featureCounts -s 2 -T 2 -p -a Saccharomyces_cerevisiae.R64-1-1.108.gtf \
-o allSamples.featureCounts.txt $(ls *.bam)
```

## **Анализ дифференциальной экспрессии в R**

далее мы можем визуализировать полученные данные в RStudio. для этого нам нужно с начало скачать необходимые пакеты данных

```
install.packages("BiocManager")
BiocManager::install("EnhancedVolcano")
BiocManager::install("DESeq2")
```

Затем вводим команды для чтения матрицы количеств из файла.

```
count_table <- read.delim("allSamples.featureCounts.txt", skip=1, row.names="Geneid") / читает файл с количествами ридов. skip=1 пропускает служебную строку-комментарий, row.names="Geneid" делает идентификаторы генов именами строк. На выходе — таблица: строки = гены, столбцы = образцы, значения = число ридов.
sample_table <- data.frame(condition=c("DL", "DL", "DL", "control", "control","control")) / создаёт таблицу условий эксперимента: 3 образца DL (обработка D-лактатом) и 3 образца control. Порядок соответствует порядку столбцов в count_table.
```

После этого мы пишем код для дифференциального анализа экспрессии генов с помощью DESeq2
```
library(DESeq2)
ddsFullCountTable <- DESeqDataSetFromMatrix(
  countData = count_table[,6:11], colData = sample_table, design = ~ condition)
dds <- DESeq(ddsFullCountTable)
res <- results(dds)
```

код для визуализации результатов DESeq2 и отбора дифференциально экспрессируемых генов (DEGs).

```
library(EnhancedVolcano)
EnhancedVolcano(res, lab = rownames(res),
                x = 'log2FoldChange', y = 'pvalue',
                pCutoff=0.05, pCutoffCol = 'padj', FCcutoff = 1,
                title="Saccharomyces cerevisiae", subtitle="45 мМ D-лактата",
                col = c("grey30", "grey30", "grey30", "red2"),
                xlab="", ylab = bquote(~-Log[10] ~ italic(p)),
                caption="", selectLab = "", legendPosition = 'none')
DEGs <- res[abs(res$log2FoldChange) > 1 & res$padj < 0.05 & complete.cases(res$padj), ]
DEGs <- DEGs[order(DEGs$log2FoldChange), ]
DEGs$gene <- row.names(DEGs)
library(openxlsx)
write.xlsx(x = DEGs, file = "DEGs_yeast.xlsx", rowNames = TRUE)
```
на выходе мы получаем вулкан-плот для дрожжей при 45 мМ D-лактата
<img width="506" height="445" alt="Снимок экрана (88)" src="https://github.com/user-attachments/assets/1f7d9216-6f10-47cc-b904-0ec86da0f9c9" />

Вулкан-плот дифференциальной экспрессии генов Saccharomyces cerevisiae при действии 45 мМ D-лактата.

По оси X отложено изменение экспрессии в логарифмической шкале (log2FoldChange), по оси Y — статистическая значимость (−log10 p). Вертикальные пунктирные линии соответствуют порогу |log2FC| = 1, горизонтальная — порогу значимости (p = 0,05; с учётом padj).

Обозначения:
Серые точки — гены, не прошедшие пороги по кратности изменения и/или значимости.
Красные точки — дифференциально экспрессируемые гены (DEGs), удовлетворяющие обоим критериям: |log2FC| > 1 и padj < 0,05.

Наблюдения:
Основная масса генов сосредоточена вблизи log2FC ≈ 0 и низких значений −log10 p, то есть экспрессия большинства генов существенно не меняется.
Выявлены DEGs как с положительным (активация), так и с отрицательным (репрессия) log2FoldChange.
Наиболее значимые гены (высокие значения −log10 p, до ~15) находятся в области положительного log2FC (примерно +1…+3), что указывает на наличие генов с сильной и статистически высокозначимой активацией.

Среди репрессированных генов (отрицательный log2FC) также есть статистически значимые, но их значения −log10 p ниже (примерно до 12).

## Вывод: 
обработка 45 мМ D-лактатом вызывает разнонаправленные изменения транскриптома дрожжей: часть генов активируется, часть репрессируется; при этом наиболее статистически значимые изменения связаны с группой активированных генов.

также после построения вулкан-плота мы можем конвертировать данные в таблицу Excel с помощью следоющей команды
```
DEGs <- res[abs(res$log2FoldChange) > 1 & res$padj < 0.05 & complete.cases(res$padj), ]
DEGs <- DEGs[order(DEGs$log2FoldChange), ]
library(openxlsx)
write.xlsx(x = DEGs, file = "DEGs_yeast.xlsx", rowNames = TRUE)
```

## Выявления влияния D-лактата

Для того, чтобы понять на что влияет D-лактат у дрожжей *Saccharomyces cerevisiae* мы выбираем "выбивающиеся" гены, те, что на Вулкан-плоте отмечены красными точками (в полученной таблице DEGs_yeast в графе log2FoldChange они будут иметь отрицательное значение)
вот некоторые из них:

<img width="1101" height="1204" alt="изображение" src="https://github.com/user-attachments/assets/6cd476d0-49fa-48f0-8366-d76f11983de8" />

Из шести генов с наиболее выраженной репрессией (отрицательный log2FoldChange) только один является верифицированным функциональным геном — AGA2 (YGL032C), участвующий в адгезии клеток при спаривании. Остальные пять — «dubious ORFs» (сомнительные открытые рамки считывания), которые, по современным представлениям, маловероятно кодируют функциональные белки. Четыре из них (YJR140W-A, YNL097W-A, YEL034C-A и частично YDR133C) перекрываются с известными верифицированными генами (HIR3, PHO23, HYP2), что может объяснять их обнаружение в анализе дифференциальной экспрессии как артефакт аннотации или как регуляторные элементы, а не самостоятельные белок-кодирующие гены.


## Список литературы
1. https://doi.org/10.1007/s00253-023-12863-z
2. https://yeastgenome.org/
