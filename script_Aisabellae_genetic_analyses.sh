################################################
#title           :Actias isabellae genomics scripts
#description     :This script combine all scripts for the analyses undertaken for the paper entitled: 
#"Genetic erosion and projected habitat loss in the protected Alpine moth Actias isabellae galliaegloria (Lepidoptera: Saturniidae)"
#author		 : Jeremy Gauthier
#email	: jeremy.gauthier@vd.ch
#date            :31.01.2026
################################################



#Mapping on reference genome

for i in `ls *.fq.gz`
	do
	name=`echo $i | sed -e 's/.fq.gz//g'`
	bwa mem GCA_964265105.1_ilGraIsab1.1_genomic.fna "$i" > map_"$name".sam
	samtools sort map_"$name".sam -o "$name"_sort.bam
	samtools view -bF 4 -q 20 "$name"_sort.bam > "$name"_sort_q20.bam
	samtools addreplacerg -r 'ID:'"$name"'' -r 'LB:'"$name"'' -r 'SM:'"$name"'' -o "$name"_sort_rg.sam "$name"_sort_q20.bam
	samtools sort "$name"_sort_rg.sam -o "$name"_sort_rg_sort.bam
	samtools index "$name"_sort_rg_sort.bam
	done

freebayes -f GCA_964265105.1_ilGraIsab1.1_genomic.fna *_sort_rg_sort.bam > Graellsia_freebayes.vcf

#STRUCTURE
#replica
for i in `seq 1 3`
	do
	#K
	for j in `seq 1 10`
		do
		mkdir st"$i"_"$j"_"$1".dir
		nb_sample=`grep -c "." $1 | awk '{print $1/2}'`
		#nb_marker=`awk '{print NF-1}' $1 | sort | uniq -c | awk '{print $2}'`
		nb_marker=`head -n 1 $1 | tr '\t' '\n' | grep "." -c | awk '{print $1-1}'`
		sed -e 's/KN/'"$j"'/g' -e 's/name_output/st'"$i"'_'"$j"'_results/g' -e 's/name_sample/'"$1"'/g' -e 's/nb_sample/'"$nb_sample"'/g' -e 's/nb_marker/'"$nb_marker"'/g' mainparams > ./st"$i"_"$j"_"$1".dir/mainparams
		cp extraparams ./st"$i"_"$j"_"$1".dir/
		cp structure ./st"$i"_"$j"_"$1".dir/
		r1=`shuf -i1-9 -n1`
		r2=`shuf -i1-9 -n1`
		r3=`shuf -i1-9 -n1`
		cp run.sh ./st"$i"_"$j"_"$1".dir/st"$i"_"$j".sh
		sed -e 's/structure/structure\ \-D\ '"$r1"''"$r2"''"$r3"'/g' ./st"$i"_"$j"_"$1".dir/st"$i"_"$j".sh > ./st"$i"_"$j"_"$1".dir/st"$i"_"$j"_2.sh
		cd ./st"$i"_"$j"_"$1".dir/
		chmod 755 ./st"$i"_"$j"_2.sh
		nohup ./st"$i"_"$j"_2.sh &
		cd ..
		done
	done


#ADEGENET

data<-read.structure("snp_bi_miss06_q50_Graellsia_freebayes.recode_gn.str",n.ind=61,n.loc=5007,onerowperind=FALSE,col.lab=1,col.pop=2,col.others=3,row.marknames=NULL,NA.char=-9,ask=F) 

sansna<-scaleGen(data,scale=F, NA.method="mean")
pca1 <- dudi.pca(sansna,cent=F,scale=F,scannf=FALSE,nf=4)
barplot(pca1$eig[1:50],main="PCA eigenvalues", col=heat.colors(50))

s.label(pca1$li,boxes=FALSE,clabel=0.4)

myCol=c('#3399CC', '#3399CC', '#339999', '#0066CC', '#0066CC', '#339999', '#990000', '#990000', '#990000', '#0066CC')
s.class(pca1$li, pop(data), col=myCol, clabel=0, xax=1,yax=2,pch=19, )
s.class(pca1$li,pop(data), col=myCol, xax=1,yax=2,pch=19, clabel = 0.8)
add.scatter.eig(pca1$eig[1:5], 4,1,1,posi = "bottomright")
s.class(pca1$li,pop(data), col=myCol, xax=2,yax=3,pch=19, clabel = 0.8)
s.class(pca1$li,pop(data), col=myCol, xax=3,yax=4,pch=19, clabel = 0.8)

s.class(pca1$li, pop(data), col=myCol, clabel=0, xax=1,yax=2,pch=19, )
add.scatter.eig(pca1$eig[1:10], 4,1,1,posi = "bottomright")
#(4x4)
s.class(pca1$li,pop(data), col=myCol, xax=2,yax=3,pch=19)
s.class(pca1$li,pop(data), xax=2,yax=4,pch=19)

barplot(pca1$eig[1:50],main="PCA eigenvalues", col=heat.colors(50))

s.label(pca1$li,boxes=FALSE,clabel=0.4)
(pca1$eig/sum(pca1$eig))*100


#HIERFSTAT

Mydata2 <- genind2hierfstat(data)
basicstat <- basic.stats(Mydata2, diploid = TRUE, digits = 3)

Ho(Mydata2[,-2])
Hs(Mydata2[,-2])
Fis(Mydata2[,-2])


#FST
pairwise.WCfst(Mydata2)

fst<-read.table("FST.txt",h=F,sep="\t")
ggplot(fst, aes(x = V2, y = V3)) +
  theme_classic()

ggplot(fst, aes(x = reorder(V2, V3), y = V3, color = V1)) +
  geom_point(size = 3) +
  coord_flip() +
  labs(x = "Comparison", y = "Genetic differentiation (FST)") +
  scale_color_manual(values = c("intra" = "forestgreen", "subpop" = "gold", "pop" = "red")) +
  scale_y_continuous(breaks=seq(0,1,0.1)) +
  theme_classic()


#GONE2

for i in `seq 1 1 10` 
	do 
	gone2 -x -r 3 -i 30 pop123_snp_bi_miss1_q50_Graellsia_freebayes.recode.vcf 
	cat one2_x_r3_i30_10times.txt  pop123_snp_bi_miss1_q50_Graellsia_freebayes.recode.vcf_GONE2_Ne_mix >> gone2_x_r3_i30_10times.txt 
	done

gone<-read.table("gone2_x_r3_i30_10times.txt",h=F,sep="\t")
ggplot(gone, aes(x = V2 , y = V4)) +
  geom_point(col="grey") +
  geom_smooth() +
  xlab("Generations") + ylab("Effective population size (Ne)") +
  scale_x_continuous(breaks=seq(0,400,25)) +
  scale_y_log10() +
  theme_light()









