##Code by Kirstin Meyer-Kaiser

library(vegan)
library(ggplot2)
library(car)
library(dplyr)
library(devtools)
library(pairwiseAdonis)
library(dbstats)
library(ggrepel)
library(ggpubr)
library(tidyverse)
library(MASS)
library(ggpattern)
library(ggplot2)
library(ggOceanMaps) #ocean mapping in gg environment
library(RColorBrewer)
library(ggspatial)

###Change in dropstone density on the seafloor###
#Read in data
apath<-file.choose() #Stone_density
Stone_density<-read.csv(apath) 
Stone_density2<-Stone_density[1:176,]

#Remove outliers for statistical test
Stone_density3<-Stone_density2[-c(5,96,153,175),]
Stone_density4<-Stone_density2[c(5,96,153,175),]
leveneTest(Stone_dens~as.character(Year),data=Stone_density3)
dens.aov<-aov(Stone_dens~as.factor(Year),data=Stone_density3)
summary(dens.aov)

#Calculate mean and SE for plotting
density_means<-aggregate(Stone_density3$Stone_dens,list(Stone_density3$Year),mean)
density_sd<-aggregate(Stone_density3$Stone_dens,list(Stone_density3$Year),sd)
n2015<-nrow(Stone_density3[Year==2015,])
n2017<-nrow(Stone_density3[Year==2017,])
nyear<-rbind(n2015,n2017)
density_se<-density_sd$x/nyear
density_summ<-as.data.frame(cbind(density_means[,1],density_means[,2],density_sd[,2],density_se[,1]))
colnames(density_summ)<-c("Year","mean","sd","se")

#Plot boxplot
EGIVfigupdate<-ggplot()+
  geom_boxplot(data=Stone_density3,aes(x=factor(Year),y=Stone_dens,group=Year),linewidth=0.3,color="darkblue",fill="darkblue",alpha=0.3)+
  geom_jitter(data=Stone_density3,aes(x=factor(Year),y=Stone_dens,group=Year),position=position_jitter(0.1),color="gray",alpha=0.5)+
  geom_point(data=density_summ,aes(x=factor(Year),y=mean),color="darkblue",size=3,alpha=1)+
  geom_errorbar(data=density_summ,aes(x=factor(Year),ymin=mean-se,ymax=mean+se),linewidth=0.5,color="darkblue",width=0.2)+
  geom_point(data=Stone_density4,aes(x=factor(Year),y=Stone_dens,group=Year),color="darkblue",shape=15,size=2)+
  theme_bw()+ylab(expression(paste(plain("Stones "),"m"^plain(-2))))+xlab("Year")+
  theme(axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12))+
  scale_y_continuous(trans="sqrt",breaks=c(0,1,2,3,4,5,10,15,20,25))+scale_x_discrete(breaks=c(2015,2017))
EGIVfigupdate
#ggsave("Fig_Stonedensupdate5.png", width=4, height=2.7, units=c("in"), bg="White",dpi=300)

###Stone size distribution between iceberg and seafloor###

#Read in data
bpath<-file.choose() #Stone_sizes
Stone_size<-read.csv(bpath) 
Stone_size$Stone_area<-replace(Stone_size$Stone_area,Stone_size$Stone_area>50,50.5)

Sizefig<-ggplot(data=Stone_size,aes(x=Stone_area,fill=Environment))+
  geom_histogram(binwidth=1,color="black",alpha=0.6)+
  scale_fill_manual(values=c("Iceberg"="orangered3","Seafloor"="darkblue"))+
  theme_bw()+xlab(expression(paste(plain("Area "),"(cm"^plain(2),")")))+
  ylab("Number of stones")+
  theme(axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12))+
  theme(legend.position="inside",legend.justification=c(0.9,0.9),legend.background=element_rect(fill="NA"))
Sizefig
#ggsave("Fig2_Stonesize.png",width=4,height=2.8,units=c("in"),bg="White",dpi=300)

#Chi-square test
icebins<-table(cut(Stone_size$Stone_area[1:500],breaks=seq(0,55,by=5)))
floorbins<-table(cut(Stone_size$Stone_area[501:1000],breaks=seq(0,55,by=5)))
con_table<-rbind(icebins,floorbins)
chisq.test(con_table)

###Iceberg salinity versus sea ice floes###

#Read in data
cpath<-file.choose() #Stone_salinity
Stone_salinity<-read.csv(cpath) 
colnames(Stone_salinity)<-c("Corelength","ECmS","StDev","Site")

Salfig<-ggplot(data=Stone_salinity)+
  geom_point(aes(x=ECmS,y=Corelength,color=as.factor(Site)),size=2.5)+
  geom_errorbar(aes(y=Corelength,xmin=ECmS-StDev,xmax=ECmS+StDev,width=.2))+ 
  geom_path(aes(x=ECmS,y=Corelength,color=as.factor(Site)),linewidth=1)+
  scale_colour_manual(values=c("Iceberg"="#88CCEE","Ice floe 7"="#117733","Ice floe 9"="#44AA99"))+
  theme_bw()+xlab("Electrical conductivity (mS/cm)")+scale_x_log10()+
  ylab("Core depth (cm)")+ylim(220,0)+geom_vline(xintercept=1.5,linetype="dashed",color="black")+
  theme(axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12))+
  guides(colour=guide_legend("Site"))
Salfig
#ggsave("Fig3_Salinity.png", width=5, height=2.5, units=c("in"), bg="White",dpi=300)

###Sessile fauna on dropstones###

#Read in data
bpath<-file.choose() #EGIV_year
Year<-read.csv(bpath) 
cpath<-file.choose() #EGIV_dropstones
Dropston<-read.csv(cpath,sep=",",row.names=1)

#Total abundance
Abund<-as.data.frame(rowSums(Dropston))
Abund2<-as.data.frame(Abund[1:176,])
colnames(Abund2)<-c("Abund")

#Remove outliers for statistical test
Abund3<-as.data.frame(Abund2[-c(67,97,145,156),])
colnames(Abund3)<-c("Abund")
Year2<-as.data.frame(Year[1:176,])
Year3<-as.data.frame(Year2[-c(67,97,145,156),])
colnames(Year3)<-c("Year")
Abund4<-data.frame(Abund2[c(67,97,145,156),])
Year4<-data.frame(Year2[c(67,97,145,156),])
testdata<-cbind(Abund3,Year3)
leveneTest(Abund~as.character(Year),data=testdata)
abund.aov<-aov(Abund~as.factor(Year),data=testdata)
summary(abund.aov)

#Calculate mean and SE for plotting
abund_means<-aggregate(Abund3,list(Year3$Year),mean)
abund_sd<-aggregate(Abund3,list(Year3$Year),sd)
n2015<-length((which(Year3$Year==2015)))
n2017<-length((which(Year3$Year==2017)))
nyear<-rbind(n2015,n2017)
abund_se<-as.data.frame(abund_sd$Abund/nyear)
abund_summ<-as.data.frame(cbind(abund_means[,1],abund_means[,2],abund_sd[,2],abund_se[,1]))
colnames(abund_summ)<-c("Year","mean","sd","se")

Boxdata<-data.frame(Abund3$Abund,Year3$Year)
colnames(Boxdata)<-c("Abund","Year")
Boxdata2<-data.frame(Abund4$Abund,Year4)
colnames(Boxdata2)<-c("Abund","Year")

#Make boxplot
Abundboxupdate<-ggplot()+
  geom_boxplot(data=Boxdata,aes(x=factor(Year),y=Abund,group=Year),linewidth=0.3,color="darkgreen",fill="darkgreen",alpha=0.3)+
  geom_jitter(data=Boxdata,aes(x=factor(Year),y=Abund,group=Year),position=position_jitter(0.1),color="gray",alpha=0.5)+
  geom_point(data=abund_summ,aes(x=factor(Year),y=mean),color="darkgreen",size=3,alpha=1)+
  geom_errorbar(data=abund_summ,aes(x=factor(Year),ymin=mean-se,ymax=mean+se),linewidth=0.5,color="darkgreen",width=0.2)+
  geom_point(data=Boxdata2,aes(x=factor(Year),y=Abund,group=Year),color="darkgreen",shape=15,size=2)+
  theme_bw()+ylab(expression(paste(plain("Total individuals "),"m"^plain(-2))))+xlab("Year")+
  theme(axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12))+
  scale_y_continuous(trans="sqrt",breaks=c(0,1,2,3,4,5,10,15,20,25))+scale_x_discrete(breaks=c(2015,2017))
Abundboxupdate
#ggsave("Fig_Abundupdate_boxse.png", width=4, height=2.7, units=c("in"), bg="White",dpi=300)

#Save box plots
ggarrange(EGIVfigupdate+rremove("xlab"),Abundboxupdate,nrow=2,ncol=1,labels=c("b","c"))
ggsave("FigX_Boxplots.png", width=4, height=5, units=c("in"), bg="White",dpi=300)

#Species richness
for (j in 1:267) {Abund$rich[j]<-sum(Dropston[j,1:13]>0, na.rm=TRUE)} 
Abund2<-Abund[1:176,]

#Remove outliers for statistical test
Abund3<-Abund2[-c(67,97,145,156),]
Year2<-as.data.frame(Year[1:176,])
Year3<-Year2[-c(67,97,145,156),]
testdata2<-cbind(Abund3,Year3)
leveneTest(rich~as.character(Year3),data=testdata2)
rich.aov<-aov(rich~as.factor(Year3),data=testdata2)
summary(rich.aov)


##Multivariate analysis
#Combine species I'm not sure about
Other<-Dropston[,c(1,2,4,6)]
Other2<-as.data.frame(rowSums(Other))
colnames(Other2)<-c("Other.sponge")
Combspec<-data.frame(Dropston[,-c(1,2,4,6)],Other2)

#Remove lines with nobody in image
Dropston2<-Combspec[-c(17,65,286,297,316,324,354,416),]
Year2<-Year[-c(17,65,286,297,316,324,354,416),]

#PERMANOVA between years
adonis2(Dropston2~Year2,data=Dropston2,permutations = 999,method="bray")
pairwise.adonis(Dropston2,Year2)

#Simper analysis
summary(simper(Dropston2,Year2,permutations=999))

#nMDS plot
Dropston.nmds<-metaMDS(Dropston2,distance="bray",autotransform=FALSE)
data.scores<-as.data.frame(Dropston.nmds[["points"]])
data.scores$Year<-Year2
data.species<-as.data.frame(Dropston.nmds[["species"]])
data.species.slim<-data.species[c("Bathyphellia","Tentorium","Other.sponge"),]
Dropston.plot<-ggplot() + 
  geom_point(data=data.scores,aes(x=MDS1,y=MDS2,color=as.factor(Year)),size=2.5,stroke=1,shape=1) +
  scale_color_manual(values=c("2015"="#332288","2017"="#117733","2021"="#CC6677","2016"="#E69F00","2019"="#0072B2"))+
  geom_text(data=data.species.slim,aes(x=MDS1,y=MDS2,label=rownames(data.species.slim)))+
  theme_bw()+
  guides(color=guide_legend("Year"))
Dropston.plot

#Stacked bar graph by phylum
Sponges<-data.frame(Dropston[,c(1:8)])
Sponge<-data.frame(rowSums(Sponges))
Cnidarians<-data.frame(Dropston[,c(9:11)])
Cnidaria<-data.frame(rowSums(Cnidarians))
Polychaetes<-data.frame(Dropston[,c(12)])
Crustaceans<-data.frame(Dropston[,c(13)])
Echinoderms<-data.frame(Dropston[,c(14:15)])
Echinoderm<-data.frame(rowSums(Echinoderms))
Phyla<-data.frame(Sponge,Cnidaria,Polychaetes,Crustaceans,Echinoderm)
colnames(Phyla)<-c("Porifera","Cnidaria","Annelida","Arthropoda","Echinodermata")

por_sum<-aggregate(Phyla$Porifera~Year$Year,FUN = mean)
colnames(por_sum)<-c("Year","Mean_density") 
por_sum$Group<-c("Porifera","Porifera","Porifera","Porifera","Porifera")
cni_sum<-aggregate(Phyla$Cnidaria~Year$Year,FUN = mean)
colnames(cni_sum)<-c("Year","Mean_density") 
cni_sum$Group<-c("Cnidaria","Cnidaria","Cnidaria","Cnidaria","Cnidaria")
ann_sum<-aggregate(Phyla$Annelida~Year$Year,FUN = mean)
colnames(ann_sum)<-c("Year","Mean_density") 
ann_sum$Group<-c("Annelida","Annelida","Annelida","Annelida","Annelida")
art_sum<-aggregate(Phyla$Arthropoda~Year$Year,FUN = mean)
colnames(art_sum)<-c("Year","Mean_density") 
art_sum$Group<-c("Arthropoda","Arthropoda","Arthropoda","Arthropoda","Arthropoda")
ech_sum<-aggregate(Phyla$Echinodermata~Year$Year,FUN = mean)
colnames(ech_sum)<-c("Year","Mean_density") 
ech_sum$Group<-c("Echinodermata","Echinodermata","Echinodermata","Echinodermata","Echinodermata")
phyl_sum<-rbind(por_sum,cni_sum,ann_sum,art_sum,ech_sum)

phyl.bar<- ggplot(data=phyl_sum, aes(fill=factor(Group,levels=c("Echinodermata","Arthropoda","Annelida","Cnidaria","Porifera")),x=factor(Year),y=Mean_density))+
  geom_bar(position="fill",stat="identity")+
  scale_fill_manual(values=c("Porifera"="#88CCEE","Cnidaria"="#AA4499","Annelida"="#332288","Arthropoda"="#44AA99","Echinodermata"="#DDCC77"),
                    breaks=c("Echinodermata","Arthropoda","Annelida","Cnidaria","Porifera"))+
  theme_classic()+ xlab("Transect year") + ylab(expression(paste(plain("Percent of community"))))+
  scale_y_continuous(labels=scales::percent)+
  guides(fill=guide_legend("Phylum"))+
  theme(legend.text=element_text(size=12),legend.title=element_text(size=14))+
  theme(axis.text.x=element_text(size=12),axis.title.x=element_text(size=14))+
  theme(axis.text.y=element_text(size=12),axis.title.y=element_text(size=14))
phyl.bar
ggsave("FigX_Phyla.png", width=5, height=2.7, units=c("in"), bg="White",dpi=300)


###Clumpedness of stones and stone fauna###

#Morisita index of dispersion for stones in each year
Mor2015<-dispindmorisita(Stone_density$Stone_dens[1:87], unique.rm = FALSE, crit = 0.05, na.rm = FALSE)
Mor2015
Mor2016<-dispindmorisita(Stone_density$Stone_dens[358:448], unique.rm = FALSE, crit = 0.05, na.rm = FALSE)
Mor2016
Mor2017<-dispindmorisita(Stone_density$Stone_dens[88:176], unique.rm = FALSE, crit = 0.05, na.rm = FALSE)
Mor2017
Mor2019<-dispindmorisita(Stone_density$Stone_dens[270:357], unique.rm = FALSE, crit = 0.05, na.rm = FALSE)
Mor2019
Mor2021<-dispindmorisita(Stone_density$Stone_dens[177:269], unique.rm = FALSE, crit = 0.05, na.rm = FALSE)
Mor2021

#Morisita index of dispersion for fauna in each year
MorS2015<-dispindmorisita(Dropston[1:87,],unique.rm = FALSE, crit = 0.05, na.rm = FALSE)
MorS2015
MorS2016<-dispindmorisita(Dropston[358:448,],unique.rm = FALSE, crit = 0.05, na.rm = FALSE)
MorS2016
MorS2017<-dispindmorisita(Dropston[88:176,], unique.rm = FALSE, crit = 0.05, na.rm = FALSE)
MorS2017
MorS2019<-dispindmorisita(Dropston[270:357,], unique.rm = FALSE, crit = 0.05, na.rm = FALSE)
MorS2019
MorS2021<-dispindmorisita(Dropston[177:269,], unique.rm = FALSE, crit = 0.05, na.rm = FALSE)
MorS2021

###Just focus on biodiversity change 2015 - 2017###

#Simper analysis 2015 - 2017
Dropston2<-Dropston[1:176,]
Year2<-Year[1:176,]
summary(simper(Dropston2,Year2,permutations=999))

#Were there increases in any of the species?
#Blue sponge
summary(aov(Dropston2$Blue.sponge~as.character(Year2),data=Dropston2))
blsp<-data.frame(Dropston2$Blue.sponge,Year2)
colnames(blsp)<-c("dens","Year")
blsp.plot<-ggplot(data=blsp,aes(x=factor(Year),y=dens)) +
  geom_boxplot(color="darkblue",fill="darkblue",alpha=0.3)+
  geom_jitter(position=position_jitter(0.1),color="darkblue",alpha=0.5)+
  theme_bw()+ylab(expression(paste(plain("Blue sponges "),"m"^plain(-2))))+xlab("Year")+
  theme(axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12))
blsp.plot

#Bubble sponge
summary(aov(Dropston2$Bubble.sponge~as.character(Year2),data=Dropston2))
bbsp<-data.frame(Dropston2$Bubble.sponge,Year2)
colnames(bbsp)<-c("dens","Year")
bbsp.plot<-ggplot(data=bbsp,aes(x=factor(Year),y=dens)) +
  geom_boxplot(color="darkblue",fill="darkblue",alpha=0.3)+
  geom_jitter(position=position_jitter(0.1),color="darkblue",alpha=0.5)+
  theme_bw()+ylab(expression(paste(plain("Bubble sponges "),"m"^plain(-2))))+xlab("Year")+
  theme(axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12))
bbsp.plot

#Caulophacus
summary(aov(Dropston2$Caulophacus~as.character(Year2),data=Dropston2))
#Lissodendoryx
summary(aov(Dropston2$Lissodendoryx~as.character(Year2),data=Dropston2))
#Tentorium
summary(aov(Dropston2$Tentorium~as.character(Year2),data=Dropston2))
#Tan sponge
summary(aov(Dropston2$Tan.sponge~as.character(Year2),data=Dropston2))
#Sponge
summary(aov(Dropston2$Sponge~as.character(Year2),data=Dropston2))
#Amphianthus
summary(aov(Dropston2$Amphianthus~as.character(Year2),data=Dropston2))
#Bathyphellia
summary(aov(Dropston2$Bathyphellia~as.character(Year2),data=Dropston2))
#Gersemia
summary(aov(Dropston2$Gersemia~as.character(Year2),data=Dropston2))
#Serpulid
summary(aov(Dropston2$Serpulid~as.character(Year2),data=Dropston2))
#Verum striolatum
summary(aov(Dropston2$Verum.striolatum~as.character(Year2),data=Dropston2))
#Poraniomorpha
summary(aov(Dropston2$Poraniomorpha~as.character(Year2),data=Dropston2))
#Comatulida
summary(aov(Dropston2$Comatulida~as.character(Year2),data=Dropston2))

###Make map of OFOS transects###

#Read in data
tpath<-file.choose() #OFOS-Transekte
Transekte<-read.csv(tpath)

basemap(60,glaciers=TRUE,shapefiles="Arctic")
map<-basemap(limits=c(-20,10,76,80),bathymetry=T,bathy.style="cb",crs=3995)
coords<-data.frame(lon=c(-4.2,-4.2,-1.7,-1.7),lat=c(78.3,79,79,78.3))

EGIVMap<-
  map +
  geom_spatial_point(data=Transekte,aes(x=StartLong,y=StartLat),color="black")+
  geom_polygon(data=transform_coord(coords),aes(x=lon,y=lat),color="black",fill=NA)+
  xlab("Longitude")+
  ylab("Latitude") +
  theme(text = element_text(size = 12))
EGIVMap

map2<-basemap(limits=c(-4.2,-1.7,78.3,79),bathymetry=F,crs=3995)
EGIV<-Transekte[Transekte$Station=="EG-IV",]
Iceberg<-Transekte[Transekte$Station=="Iceberg",]
map2

T2015<-EGIV[EGIV$Year=="2015",]

TransectMap<-ggplot()+
  geom_point(data=T2015,aes(x=EndLong,y=EndLat),color="cornflowerblue",shape=16,size=4)+
  geom_point(data=T2015,aes(x=StartLong,y=StartLat),color="cornflowerblue",shape=16,size=4)+
  geom_segment(data=T2015,aes(x=StartLong,y=StartLat,xend=EndLong,yend=EndLat),color="cornflowerblue",linewidth=3)+
  
  geom_point(data=Transekte,aes(x=StartLong,y=StartLat,color=as.factor(Year),shape=as.factor(Station)),size=2.5)+
  scale_shape_manual(values=c("EG-IV"=16,"Iceberg"=15))+
  geom_point(data=EGIV,aes(x=EndLong,y=EndLat,color=as.factor(Year)),shape=16,size=2.5)+
  geom_segment(data=EGIV,aes(x=StartLong,y=StartLat,xend=EndLong,yend=EndLat,color=as.factor(Year)),linewidth=1.5)+
  scale_color_manual(values=c("2014"="coral","2015"="cornflowerblue","2016"="darkgoldenrod1","2017"="gray","2019"="darkorchid","2021"="mediumturquoise","Iceberg"="black"))+
  geom_point(data=Iceberg,aes(x=StartLong,y=StartLat),color="black",shape=15,size=3)+
  xlab("Longitude")+ylab("Latitude")+theme(text=element_text(size=12))+
  xlim(-3.7,-2.7)+ylim(78.4,79)+
  guides(color=guide_legend("Transect year"),shape=guide_legend(""))+
  theme_light()+theme(axis.text.x=element_text(size=12),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=12),axis.title.y=element_text(size=12))+
  theme(legend.text=element_text(size=12),legend.title=element_text(size=12))
TransectMap

AllMap<-ggarrange(EGIVMap,TransectMap,nrow=1,ncol=2,common.legend=F,widths=c(1.2,0.7),labels=c("a","b"))
AllMap
ggsave("FigX_mapupdate.png",width=12,height=4,units=c("in"),bg="White",dpi=300)

###Revisions - see if stones sizes different 2015-2017###

#Read in data
zpath<-file.choose() #Dropstone sizes 2015-2017
Stone_size<-read.csv(zpath) 
Stone_size$Area_cm2<-replace(Stone_size$Area_cm2,Stone_size$Area_cm2>50,50.5)

#Chi-square test
Y15bins<-table(cut(Stone_size$Area_cm2[1:286],breaks=seq(0,55,by=5)))
Y17bins<-table(cut(Stone_size$Area_cm2[287:534],breaks=seq(0,55,by=5)))
con_table<-rbind(Y15bins,Y17bins)
chisq.test(con_table)

Sizefig2<-ggplot(data=Stone_size,aes(x=Area_cm2,fill=as.factor(Year)))+
  geom_histogram(binwidth=1,color="black",alpha=0.6)+
  scale_fill_manual(values=c("2015"="orangered3","2017"="darkblue"),name="Year")+
  theme_bw()+xlab(expression(paste(plain("Area "),"(cm"^plain(2),")")))+
  ylab("Number of stones")+
  theme(axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12))
Sizefig2
ggsave("FigX_sizes.png",width=6,height=3,units=c("in"),bg="White",dpi=300)

Sizefig3<-ggplot(data=Stone_size,aes(x=factor(Year),y=Area_cm2,group=Year))+
  geom_boxplot(color="darkblue",fill="darkblue",alpha=0.3)+
  geom_jitter(position=position_jitter(0.1),color="darkblue",alpha=0.5)+
  theme_bw()+ylab(expression(paste(plain("Stones "),"m"^plain(-2))))+xlab("Year")+
  theme(axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12))
  #scale_y_continuous(trans="sqrt",breaks=c(0,1,2,3,4,5,10,15,20,25))+scale_x_discrete(breaks=c(2015,2017))
Sizefig3

size.aov<-aov(Stone_size$Area_cm2~as.factor(Year),data=Stone_size)
model.tables(size.aov,"means")
model.tables(size.aov,se=TRUE)

