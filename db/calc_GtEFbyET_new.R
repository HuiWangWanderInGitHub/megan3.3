# Run from db/ to build the legacy needleleaf/broadleaf lookup.
read_species <- function(path) {
  ef <- read.csv(path)
  keys <- c("VegID", "GrowthForm", paste0("EF", 1:19), paste0("LDF", 3:6))
  ef <- ef[!duplicated(ef[keys]), ]
  if (anyDuplicated(ef$VegID)) stop("Conflicting EF/LDF or growth form for the same VegID")
  ef
}

#Original Files
EF=read_species("./orig/EFv210806.csv")

SpCrop=read.csv("./orig/SpeciationCrop210806.csv" , sep=",")  
SpHerb=read.csv("./orig/SpeciationHerb210806.csv" , sep=",")
SpShru=read.csv("./orig/SpeciationShrub210806.csv", sep=",")  
SpTree=read.csv("./orig/SpeciationTree210725.csv" , sep=","); SpTree=SpTree[,c(1:3)]  
#----------------------------------------------------------
SpCrop$Gtyp="Crop"
SpHerb$Gtyp="Herb"
SpShru$Gtyp="Shrub"
SpTree$Gtyp="Tree"
SpColumnNames=c("EcotypeID","VegID","SpFrac","Gtyp")

colnames(SpCrop)=SpColumnNames
colnames(SpHerb)=SpColumnNames
colnames(SpShru)=SpColumnNames
colnames(SpTree)=SpColumnNames

#Create new Speciation{Ntr,Btr}.csv files
df=merge(EF[c("VegID","GrowthForm")],SpTree, by="VegID",all.y = T)              #Add growthForm column

   #Needleleaf trees
   SpNtr=subset(df,GrowthForm=="Ntr")                                           #Get only Ntr species.
   NtEtFracs=aggregate(x = SpNtr$SpFrac, by=list(et=SpNtr$EcotypeID),FUN=sum)   #Compute partial-fraction: Ntr/tree
   for (i in c(1:nrow(NtEtFracs))){
     k=max(NtEtFracs$x[i],1e-23)
     et=NtEtFracs$et[i]
     SpNtr$SpFrac[which(SpNtr$EcotypeID==et)]=SpNtr$SpFrac[which(SpNtr$EcotypeID==et)]/k
   }
   #Broadleaf trees
   SpBtr=subset(df,GrowthForm=="Btr")                                           #Get only Btr species.
   BtEtFracs=aggregate(SpBtr$SpFrac,by=list(et=SpBtr$EcotypeID),FUN=sum)        #Compute partial fraction: Btr/Tree
   for (i in seq_len(nrow(BtEtFracs))){
     k =max(1e-23,BtEtFracs$x[i])
     et=BtEtFracs$et[i]   
     SpBtr$SpFrac[which(SpBtr$EcotypeID==et)]=SpBtr$SpFrac[which(SpBtr$EcotypeID==et)]/k   
   }
   ##I can write the new files:
   #write.csv(SpNtr[c("EcotypeID","VegID","SpFrac")],"./SpeciationNtree.csv")
   #write.csv(SpBtr[c("EcotypeID","VegID","SpFrac")],"./SpeciationBtree.csv")
   
SpNtr=SpNtr[SpColumnNames]; SpNtr$Gtyp="Ntr"
SpBtr=SpBtr[SpColumnNames]; SpBtr$Gtyp="Btr"
# All in one File:
   
df_list=list(crop=SpCrop,herb=SpHerb,shrub=SpShru,neddle=SpNtr,broad=SpBtr)
SpDF=do.call(rbind,df_list)
rownames(SpDF)=NULL
write.csv(SpDF,"SpeciationAll.csv")
#===============================================================================
#
#Calculo el EF de cada "growth-type" (GT) agrupado por Ecotype

#Original Files
EF=read_species("./orig/EFv210806.csv")
SP=read.csv("./SpeciationAll.csv" , sep=",");

#Merge by VegID
M=merge(EF,SP,by = "VegID")
#Select only used columns
M[c("References","Comment","X","Family","GenusGroup","CommonName","Type","GrowthForm","VegID")]=NULL
#Multiply EF by Fraction and then Sum
efs=c(paste("EF",c(1:19),sep=""),paste("LDF",c(3:6),sep=""))
for (i in 3:6) M[[paste0("LDF",i)]] <- M[[paste0("LDF",i)]] * M[[paste0("EF",i)]]
M[efs]=M[efs]*M$SpFrac

DF=aggregate(M[efs],by=list(gt=M$Gtyp,et=M$EcotypeID),FUN=sum)
for (i in 3:6) {
  potential <- DF[[paste0("EF",i)]]
  ldf <- paste0("LDF",i)
  DF[[ldf]] <- ifelse(potential > 0, DF[[ldf]] / potential, 0)
}
DF=DF[order(DF$gt),]
DF=format(DF,digits=3,nsmall=3)
write.table(DF,"GtEFbyEcotype_new.csv",sep=",",dec=".",quote = F,row.names = F,col.names = F)
  
rm(list=ls())
