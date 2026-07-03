#https://www.ncbi.nlm.nih.gov/datasets/gene/GCF_040712315.1/
#downloaded dataset keeping 1 sequence per gene


# Dependencies
library(ggplot2)
library(dplyr)
library(tibble)
library(stringr)


# Load data
cs = read.delim("~/Downloads/csativa_ncbi_dataset.tsv")


# Data processing
cs <- cs %>%  
  as_tibble() %>% 
  dplyr::rename_with(tolower) %>% 
  select(-c(transcripts.accession, locus.tag)) %>% 
  select(chromosome, everything())


# Plot n.proteins vs chromosome 
# filter by gene.type = protein-coding
cs %>% 
  filter(gene.type == "protein-coding") %>% 
  count(chromosome) %>% 
  ggplot(aes(x = reorder(chromosome, n), y = n)) +
  geom_col(alpha = 0.8, fill = "darkblue") + 
  coord_flip() + 
  labs(x = "", 
       y = "N. proteins", 
       title = expression(italic("Castanea sativa"))) +
  theme_light()


# Add Chr length 
# I will add 2000 bp to the last 'stop' coordinate
chrsLength <-  cs %>% 
  group_by(chromosome) %>% 
  filter(end == max(end)) %>% 
  transmute(chromosome, chrLength = end + 2000) %>% 
  distinct()

chrsLength  



# Plot n proteins vs Chr. length

#install.packages("ggthemes")
cs %>% 
  count(chromosome) %>% 
  inner_join(chrsLength, by = "chromosome") %>% 
  ggplot(aes(x = chrLength/1e6, y = n)) + 
  geom_point() + 
  labs(x = "Mbp", y = "N. proteins", 
       title = expression(italic("Castanea sativa"))) + 
  theme_light() + 
  geom_smooth(method = "lm")

cs %>% 
  count(chromosome) %>% 
  inner_join(chrsLength, by = "chromosome") %>% 
  ggplot(aes(x = chrLength/1e6, y = n, color = chromosome)) + 
  geom_point() + 
  labs(x = "Mbp", y = "N. proteins", 
       title = expression(italic("Castanea sativa"))) +
  theme_light()

cs %>% 
  filter(chromosome == "1") %>% 
  select(-accession, -gene.id, -protein.accession)  %>% 
  count(symbol, sort = TRUE) %>% 
  filter(n > 1)

cs %>% 
  filter(chromosome == "1") %>% 
  select(-accession, -gene.id, -protein.accession)  %>% 
  distinct(symbol, .keep_all = TRUE)   # keep 1 protein / locus 


library(IRanges)
library(GenomicRanges)
# Break LG1 into smaller regions with sliding window



splitChr <- function(mychr) {
  
  # Extract chromosome length 
  mychrlength <-  chrsLength %>% 
    filter(chromosome == mychr) %>% 
    pull(chrLength)
  
  # Create IRanges object 
  ir <- IRanges(start = c(1), width = mychrlength)
  irwind <- slidingWindows(x = ir, width = 1000000, step = 500000)
  chrwindows <- irwind[[1]]
  
  chrwindows
}

addNloci <- function(ir, dataset, mychr) {
  dataset <- filter(dataset, chromosome == mychr)
  
  sapply(seq_along(ir), function(w) {
    sw <- start(ir[w])
    ew <- end(ir[w])
    
    sum(dataset$begin > sw & dataset$end <= ew)
  })
}

mylevels  = cs %>% pull(chromosome) %>% unique() %>% str_sort(numeric = TRUE)

mychr <-  mylevels[1]

my_ir <- splitChr(mychr)


# Add n.loci as metadata column 
mcols(my_ir)$loci <- addNloci(my_ir, cs, mychr)

# Create dataset 
tmp <- tibble(
  loci = mcols(my_ir)$loci,
  window = end(my_ir),
  chr = mychr)

byChr <- tmp 



mychr <-  mylevels[2]
my_ir <- splitChr(mychr)
mcols(my_ir)$loci <- addNloci(my_ir, cs, mychr)
tmp <- tibble(
  loci = mcols(my_ir)$loci,
  window = end(my_ir),
  chr = mychr)
byChr <- bind_rows(byChr, tmp)
byChr


mychr <-  mylevels[3]
my_ir <- splitChr(mychr)
mcols(my_ir)$loci <- addNloci(my_ir, cs, mychr)
tmp <- tibble(
  loci = mcols(my_ir)$loci,
  window = end(my_ir),
  chr = mychr)
byChr <- bind_rows(byChr, tmp)
byChr


mychr <-  mylevels[4]
my_ir <- splitChr(mychr)
mcols(my_ir)$loci <- addNloci(my_ir, cs, mychr)
tmp <- tibble(
  loci = mcols(my_ir)$loci,
  window = end(my_ir),
  chr = mychr)
byChr <- bind_rows(byChr, tmp)
byChr


mychr <-  mylevels[10]
my_ir <- splitChr(mychr)
mcols(my_ir)$loci <- addNloci(my_ir, cs, mychr)
tmp <- tibble(
  loci = mcols(my_ir)$loci,
  window = end(my_ir),
  chr = mychr)
byChr <- bind_rows(byChr, tmp)
byChr



byChr %>% 
  mutate(chr = factor(chr, levels = mylevels)) %>% 
  ggplot(aes(x = window/1000000, y = loci, color = chr)) + 
  geom_point() +
  facet_wrap(~chr, scales = "free_x") + 
  labs(x = "N. genes", 
       y = "length (Mb)", 
       title = "Genes / 1Mb" , 
       subtitle = "over chromosome length") +
  theme(legend.position = "none") +
  theme(axis.text=element_text(size=8),
        axis.title.x = element_text(size = 8),
        axis.title.y = element_text(size = 8))


# save the object
saveRDS(byChr, file = "results/byChr.rds")
