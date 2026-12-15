library(ape)
library(diagram)
library(lme4)
library(lubridate)
library(mapi)
library(pairate)
library(seraphim)
library(sf)
library(sp)
library(tibble)

# 1. Analysing the distribution of the sizes of the clades introduced into Belgium for each VOC
# 2. Visualising the preliminary discrete phylogeographic reconstructions and introduction times
# 3. Extracting the spatio-temporal information embedded in posterior trees (continuous analyses)
# 4. Estimating the p1 and p2 metrics to caracterise the dynamics of introduction into Belgium
# 5. Computing geographic distances, connectivity and mobility metrics between post codes/provinces
# 6. Estimating the weighted diffusion coefficent and isolation-by-distance (IBD) signal metrics
# 7. Estimating the Shannon entropy value (phylogenetic structure) associated with each province
# 8. Visualising the introduction and dispersal statistics (and the size of the introduced clades)
# 9. Mapping the dispersal history of viral lineages inferred for each VOC (continuous analyses)
# 10. Mapping the VOC IBD patterns using MAPI, with the patristic distance as distance metric
# 11. Generating some null dispersal models through a phylogenetic branch randomisation approach
# 12. Evaluating the association between viral lineage dispersal location and population density
# 13. Investigating the impact of administrative borders on the dispersal frequency of lineages
# 14. Investigating the covariates of the weighted diffusion coefficient and the transition rates
# 15. Investigating the association between patristic distances and connectivity or mobility metric
# 16. Investigating the association between the connectivity and viral lineage diffusion velocity
# 17. Investigating the covariates associated with the lineage dispersal frequency among provinces
# 18. Estimating and comparing the patterns of transition rates between different age categories

showingPlots = FALSE # showingPlots = TRUE
variants = c("Alpha","Delta","O-BA1"); variant_names = c("Alpha","Delta","Omicron (BA.1)"); variantColours1 = c(); variantColours2 = c()
variantColours1[1] = rgb(250,165,26,255,maxColorValue=255); variantColours2[1] = rgb(250,165,26,100,maxColorValue=255) # orange (Alpha)
variantColours1[2] = rgb(222,67,39,255,maxColorValue=255); variantColours2[2] = rgb(222,67,39,100,maxColorValue=255) # red (Delta)
variantColours1[3] = rgb(70,118,187,255,maxColorValue=255); variantColours2[3] = rgb(70,118,187,100,maxColorValue=255) # blue (Omicron-BA.1)
postCodes_lam08 = shapefile("Administrative_shapefiles/Belgium_post_codes_1.shp") # Belgian Lambert 2008 (EPSG: 3812)
nis5Codes_lam08 = shapefile("Administrative_shapefiles/Belgium_NIS5_codes_1.shp") # Belgian Lambert 2008 (EPSG: 3812)
provinces_wgs84 = shapefile("Administrative_shapefiles/Belgium_GADM_admin2.shp")
regions_wgs84 = shapefile("Administrative_shapefiles/Belgium_GADM_admin1.shp")
country_wgs84 = shapefile("Administrative_shapefiles/Belgium_GADM_admin0.shp")
if (!file.exists("Administrative_shapefiles/Belgium_post_codes_2.shp"))
	{
		postCodes_wgs84 = st_transform(st_as_sf(postCodes_lam08), crs(country_wgs84))
		st_write(postCodes_wgs84, "Administrative_shapefiles/Belgium_post_codes_2.shp")
	}
if (!file.exists("Administrative_shapefiles/Belgium_NIS5_codes_2.shp"))
	{
		nis5Codes_wgs84 = st_transform(st_as_sf(nis5Codes_lam08), crs(country_wgs84))
		st_write(nis5Codes_wgs84, "Administrative_shapefiles/Belgium_NIS5_codes_2.shp")
	}
if (!file.exists("Administrative_shapefiles/Belgium_provinces_pr.shp"))
	{
		provinces_lam08 = st_transform(st_as_sf(provinces_wgs84), crs(postCodes_lam08))
		st_write(provinces_lam08, "Administrative_shapefiles/Belgium_provinces_pr.shp")
	}
if (!file.exists("Administrative_shapefiles/Belgium_regions_proj.shp"))
	{
		regions_lam08 = st_transform(st_as_sf(regions_wgs84), crs(postCodes_lam08))
		st_write(regions_lam08, "Administrative_shapefiles/Belgium_regions_proj.shp")
	}
if (!file.exists("Administrative_shapefiles/Belgium_borders_proj.shp"))
	{
		country_lam08 = st_transform(st_as_sf(country_wgs84), crs(postCodes_lam08))
		st_write(country_lam08, "Administrative_shapefiles/Belgium_borders_proj.shp")
	}
postCodes_wgs84 = shapefile("Administrative_shapefiles/Belgium_post_codes_2.shp")
nis5Codes_wgs84 = shapefile("Administrative_shapefiles/Belgium_NIS5_codes_2.shp")
provinces_lam08 = shapefile("Administrative_shapefiles/Belgium_provinces_pr.shp")
regions_lam08 = shapefile("Administrative_shapefiles/Belgium_regions_proj.shp")
country_lam08 = shapefile("Administrative_shapefiles/Belgium_borders_proj.shp")
nberOfExtractionFiles = 100; wgs84 = CRS("+init=epsg:4326")

# 1. Analysing the distribution of the sizes of the clades introduced into Belgium for each VOC

for (h in 1:length(variants))
	{
		files = list.files(paste0("All_preliminary_DTA_runs/",variants[h],"/"))
		tree_file = files[which((grepl(".tree",files))&(!grepl(".trees",files)))]
		if (!file.exists(gsub(".tree",".rds",paste0("All_preliminary_DTA_runs/",variants[h],"/",tree_file))))
			{
				tree = readAnnotatedNexus(paste0("All_preliminary_DTA_runs/",variants[h],"/",tree_file))
				saveRDS(tree, gsub(".tree",".rds",paste0("All_preliminary_DTA_runs/",variants[h],"/",tree_file)))
			}	
	}
for (h in 1:length(variants))
	{
		files = list.files(paste0("All_preliminary_DTA_runs/",variants[h],"/"))
		tree_file = files[which((grepl(".tree",files))&(!grepl(".trees",files)))]
		if (!file.exists(gsub(".tree",".csv",paste0("All_preliminary_DTA_runs/",variants[h],"/",tree_file))))
			{
				xml_file = paste0("All_preliminary_DTA_runs/",variants[h],"/",files[which(grepl(".xml",files))])
				txt = scan(xml_file, what="", sep="\n", quiet=T, blank.lines.skip=F)
				dates_txt = txt[which(grepl("<date value=",txt))]; dates = rep(NA, length(dates_txt))
				for (i in 1:length(dates)) dates[i] = as.numeric(unlist(strsplit(dates_txt[i],"\""))[2])
				tree = treeio::read.beast(paste0("All_preliminary_DTA_runs/",variants[h],"/",tree_file))
				tip_depths = node.depth.edgelength(as.phylo(tree)); max_depth = max(tip_depths)
				tab = as.data.frame(as_tibble(tree)); tab$height = max_depth - tip_depths
				tab = tab[-which(tab[,"parent"]==tab[,"node"]),]; tab = tab[,1:7]
				colnames(tab) = c("node1","node2","length","tipLabel","height2","length2","endLoc")
				tmp = matrix(nrow=dim(tab)[1], ncol=4); colnames(tmp) = c("height1","startLoc","startYear","endYear")
				tab = cbind(tab,tmp); mostRecentSamplingDatum = max(dates)
				tab = tab[,c("node1","node2","length","height1","height2","startYear","endYear","startLoc","endLoc","tipLabel")]
				for (i in 1:dim(tab)[1])	
					{
						index = which(tab[,"node2"]==tab[i,"node1"])
						if (length(index) == 1)
							{
								tab[i,"height1"] = tab[index,"height2"]; tab[i,"startLoc"] = tab[index,"endLoc"]
							}
					}
				tab[,"startYear"] = mostRecentSamplingDatum-tab[,"height1"]
				tab[,"endYear"] = mostRecentSamplingDatum-tab[,"height2"]
				write.csv(tab, gsub(".tree",".csv",paste0("All_preliminary_DTA_runs/",variants[h],"/",tree_file)))
			}
	}
introduction_dates_list = list(); clades_list = list(); clade_sizes_list = list()
for (h in 1:length(variants))
	{
		files = list.files(paste0("All_preliminary_DTA_runs/",variants[h],"/"))
		tree_file = files[which((grepl(".tree",files))&(!grepl(".trees",files)))]
		tab = read.csv(gsub(".tree",".csv",paste0("All_preliminary_DTA_runs/",variants[h],"/",tree_file)), head=T)
		indices = which((tab[,"startLoc"]=="other")&(tab[,"endLoc"]=="Belgium")); 
		introduction_dates_list[[h]] = (tab[indices,"startYear"]+tab[indices,"endYear"])/2
		clades = list(); clade_sizes = rep(NA,length(indices))
		for (i in 1:length(indices))
			{
				clade = tab[indices[i],]
				branch_indices = which(tab[,"node1"]==tab[indices[i],"node2"])
				if (length(branch_indices) > 0)
					{
						while (length(branch_indices) > 0)
							{
								clade = rbind(clade, tab[branch_indices,])
								branch_indices = which(tab[,"node1"]%in%tab[branch_indices,"node2"])
							}
						if (length(which(clade[,"endLoc"]=="other")) > 0)
							{
								clade = clade[-which(clade[,"endLoc"]=="other"),]
							}
					}
				clades[[i]] = clade; clade_sizes[i] = length(which(!clade[,"node2"]%in%clade[,"node1"]))
			}
		clades_list[[h]] = clades; clade_sizes_list[[h]] = clade_sizes
		ci95 = round(t.test(clade_sizes)$conf.int,1); percentile_range = round(quantile(clade_sizes,c(0.025,0.975)),1)
		cat(variants[h],": \n",sep=""); cat("\t- number of introduced clades = ",length(clades),"\n",sep="")
		cat("\t- percentage of singletons = ",round((sum(clade_sizes==1)/length(clades))*100,1),"%\n",sep="")
		cat("\t- mean introduced clade size = ",round(mean(clade_sizes),1),", 95% CI = [",ci95[1],"-",ci95[2],"]\n",sep="")
		cat("\t- mean introduced clade size = ",round(mean(clade_sizes),1),", 2.5th-97.5th percentile interval = [",percentile_range[1],"-",percentile_range[2],"]\n",sep="")
	}
		# Alpha: number of introduced clades = 1002, percentage of singletons = 61.6%, mean introduced clade size = 5.2, 95% CI = [4.1-6.4]
		# Delta: number of introduced clades = 1657, percentage of singletons = 64.8%, mean introduced clade size = 3.3, 95% CI = [2.8-3.7]
		# O-BA1: number of introduced clades = 2640, percentage of singletons = 78.9%, mean introduced clade size = 2.0, 95% CI = [1.7-2.3]
for (h in 1:length(variants))
	{
		files = list.files(paste0("All_preliminary_DTA_runs/",variants[h],"/"))
		trees_file = files[which(grepl(".trees",files)&grepl("100",files))]
		xml_file = paste0("All_preliminary_DTA_runs/",variants[h],"/",files[which(grepl(".xml",files))])
		txt = scan(xml_file, what="", sep="\n", quiet=T, blank.lines.skip=F)
		dates_txt = txt[which(grepl("<date value=",txt))]; dates = rep(NA, length(dates_txt))
		for (i in 1:length(dates)) dates[i] = as.numeric(unlist(strsplit(dates_txt[i],"\""))[2])
		mostRecentSamplingDatum = max(dates)
		localTreesDirectory = paste0("All_preliminary_DTA_runs/",variants[h],"/",gsub(".trees","_ext",trees_file))
		if (!dir.exists(localTreesDirectory)) dir.create(localTreesDirectory)
		allTrees = scan(paste0("All_preliminary_DTA_runs/",variants[h],"/",trees_file), what="", sep="\n", quiet=T, blank.lines.skip=F)
		treeIndices = which(grepl("tree STATE_",allTrees)) # one posterior tree per line, 100 of them in the "_100.trees" files
		lastIndex = which(allTrees=="\t\t;")[length(which(allTrees=="\t\t;"))] # end of the "translate" block (the first ";" closes the "taxa" block)
		for (i in 1:nberOfExtractionFiles)
			{
				if (!file.exists(paste0(localTreesDirectory,"/TreeExtractions_",i,".csv")))
					{
						tmp_file = paste0(localTreesDirectory,"/Tree_tmp_",i,".trees")
						write(c(allTrees[c(1:lastIndex,treeIndices[i])],"End;"), tmp_file)
						tree = treeio::read.beast(tmp_file); file.remove(tmp_file)
						tip_depths = node.depth.edgelength(as.phylo(tree)); max_depth = max(tip_depths)
						tab = as.data.frame(as_tibble(tree)); tab$height = max_depth-tip_depths
						tab = tab[which(tab[,"parent"]!=tab[,"node"]),]
						tab = tab[,c("parent","node","branch.length","height","location","label")]
						colnames(tab) = c("node1","node2","length","height2","endLoc","tipLabel")
						tmp = matrix(nrow=dim(tab)[1], ncol=4); colnames(tmp) = c("height1","startLoc","startYear","endYear"); tab = cbind(tab,tmp)
						tab = tab[,c("node1","node2","length","height1","height2","startYear","endYear","startLoc","endLoc","tipLabel")]
						indices = match(tab[,"node1"], tab[,"node2"])
						tab[,"height1"] = tab[indices,"height2"]; tab[,"startLoc"] = tab[indices,"endLoc"]
						tab[,"startYear"] = mostRecentSamplingDatum-tab[,"height1"]; tab[,"endYear"] = mostRecentSamplingDatum-tab[,"height2"]
						write.csv(tab, paste0(localTreesDirectory,"/TreeExtractions_",i,".csv"), row.names=F, quote=F)
					}
			}
		rm(allTrees) # gc()
	}
for (h in 1:length(variants))
	{
		files = list.files(paste0("All_preliminary_DTA_runs/",variants[h],"/"))
		trees_file = files[which(grepl(".trees",files)&grepl("100",files))]
		localTreesDirectory = paste0("All_preliminary_DTA_runs/",variants[h],"/",gsub(".trees","_ext",trees_file))
		nberOfIntroductionEvents = rep(NA, nberOfExtractionFiles)
		for (i in 1:nberOfExtractionFiles)
			{
				tab = read.csv(paste0(localTreesDirectory,"/TreeExtractions_",i,".csv"))
				nberOfIntroductionEvents[i] = sum((tab[,"startLoc"]=="other")&(tab[,"endLoc"]=="Belgium"))
			}
		meanV = round(mean(nberOfIntroductionEvents)); hpd95 = round(hdi(nberOfIntroductionEvents))
		cat(variants[h],": ",meanV," introduction events, 95% HPD = [",hpd95[1],", ",hpd95[2],"]\n",sep="")
	}
		# Alpha: 1008 introduction events, 95% HPD = [995, 1018]
		# Delta: 1677 introduction events, 95% HPD = [1651, 1694]
		# O-BA1: 2668 introduction events, 95% HPD = [2635, 2690]
		
# 2. Visualising the preliminary discrete phylogeographic reconstructions and introduction times

pdf(paste0("Figure_1a_NEW.pdf"), width=11.0, height=3.8)
par(mfrow=c(1,3), oma=c(0,0,0,0), mar=c(0,0,0,0), lwd=0.4, col="gray30", col.axis="gray30", fg="gray30")
for (h in 1:length(variants))
	{
		files = list.files(paste0("All_preliminary_DTA_runs/",variants[h],"/"))
		tree_file = files[which((grepl(".tree",files))&(!grepl(".trees",files)))]
		tree = readRDS(gsub(".tree",".rds",paste0("All_preliminary_DTA_runs/",variants[h],"/",tree_file)))
		tree$edge.length[which(is.na(tree$edge.length))] = 10^-4
		cols = rep("gray60",dim(tree$edge)[1]); lwds = rep(0.1,dim(tree$edge)[1])
		for (i in 1:dim(tree$edge)[1])
			{
				if ((tree$edge[i,1]%in%tree$edge[,2])&(!is.null(tree$annotations[[i]])))
					{
						index = which(tree$edge[,2]==tree$edge[i,1])
						if ((tree$annotations[[index]]$location=="Belgium")&(tree$annotations[[i]]$location=="Belgium"))
							{
								cols[i] = variantColours1[h]; lwds[i] = 0.4
							}
					}
			}
		plot(tree, type="fan", show.tip.label=F, show.node.label=F, edge.width=lwds, cex=0.6, align.tip.label=3, col="gray30", edge.color=cols)
		for (i in 1:dim(tree$edge)[1])
			{
				if ((!is.null(tree$annotations[[i]]))&&((!tree$edge[i,2]%in%tree$edge[,1])&(grepl("Belgium",tree$tip.label[tree$edge[i,2]]))))
					{
						nodelabels(node=tree$edge[i,2], pch=16, cex=0.3, col=variantColours1[h])
						nodelabels(node=tree$edge[i,2], pch=1, cex=0.3, col="gray30", lwd=0.5)
					}
				if ((!is.null(tree$annotations[[i]]))&&(tree$annotations[[i]]$location == "Belgium"))
					{
						index = which(tree$edge[,2]==tree$edge[i,1])
						if (tree$annotations[[index]]$location != "Belgium")
							{
								nodelabels(node=tree$edge[i,2], pch=16, cex=0.6, col=variantColours1[h])
								nodelabels(node=tree$edge[i,2], pch=1, cex=0.6, col="gray30", lwd=0.5)
							}
					}
			}
		add.scale.bar(x=0.67, y=-0.98, length=3/12, ask=F, lwd=0.75 , lcol="gray30", cex=0.7, col="white")
		mtext("3 months", line=-26.3, at=0.79, col="gray30", cex=0.9)
	}
dev.off()

pdf(paste0("Figure_1b_NEW.pdf"), width=10.5, height=1.5) # dev.new(width=10.5, height=1.15)
par(oma=c(0,0,0,0), mar=c(1.5,2.9,0.5,0.7), lwd=0.4, col="gray30", col.axis="gray30", fg="gray30")
xMin = 9999; xMax = -9999
for (h in 1:length(variants))
	{
		if (xMin > min(introduction_dates_list[[h]])) xMin = min(introduction_dates_list[[h]])
		if (xMax < max(introduction_dates_list[[h]])) xMax = max(introduction_dates_list[[h]])
	}
for (h in 1:length(variants))
	{
		if (h == 1) plot(density(introduction_dates_list[[h]]), col=NA, ann=F, axes=F, xlim=c(xMin,2022.245), ylim=c(-0.15,7.5))
		polygon(density(introduction_dates_list[[h]]), col=variantColours2[h])
		lines(density(introduction_dates_list[[h]]), col=variantColours2[h], lwd=1)
	}
labels = c("2020-10-01","2021-01-01","2021-04-01","2021-07-01","2021-10-01","2022-01-01","2022-04-01","2022-07-01","2022-10-01")
ats = decimal_date(ymd(labels))
axis(side=1, cex.axis=0.8, lwd=0.4, lwd.tick=0.4, tck=-0.06, col="gray30", col.axis="gray30", mgp=c(0,0.25,0), at=ats, label=labels)
axis(side=2, cex.axis=0.8, lwd=0.4, lwd.tick=0.4, tck=-0.06, col="gray30", col.axis="gray30", mgp=c(0,0.40,0), at=seq(0,10,2))
title(ylab="Density      ", cex.lab=0.9, mgp=c(1.6,0,0), col.lab="gray30")
dev.off()

# 3. Extracting the spatio-temporal information embedded in posterior trees (continuous analyses)

randomSampling = FALSE; nberOfTreesToSample = nberOfExtractionFiles; coordinateAttributeName = "coordinates"; nberOfCores = 10
for (h in 1:length(variants))
	{
		if (!file.exists(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.txt")))
			{
				xml = scan(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.xml"), what="", sep="\n", quiet=T, blank.lines.skip=F)
				taxa = xml[which(grepl("<taxon id=",xml))]; metadata = data.frame(matrix(nrow=length(taxa), ncol=4))
				for (i in 1:length(taxa)) taxa[i] = gsub("\t\t<taxon id=\"","",gsub("\">","",taxa[i]))
				colnames(metadata) = c("trait","collection_date","latitude","longitude"); metadata[,"trait"] = taxa
				for (i in 1:dim(metadata)[1])
					{
						index = which((grepl("<taxon id=",xml))&(grepl(taxa[i],xml)))
						metadata[i,"collection_date"] = as.numeric(gsub("\t\t\t<date value=\"","",gsub("\" direction=\"forwards\" units=\"years\"/>","",xml[index+1])))
						metadata[i,"latitude"] = as.numeric(gsub("\t\t\t\t","",xml[index+3])); metadata[i,"longitude"] = as.numeric(gsub("\t\t\t\t","",xml[index+6]))
					}
				write.table(metadata, paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.txt"), row.names=F, quote=F, sep="\t")
			}	else	{
				metadata = read.table(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.txt"), head=T)
			}
		files = list.files(paste0("All_BEAST_RRW_analyses/",variants[h],"/")); files = files[which(grepl(".trees",files))]
		for (i in 1:length(files))
			{
				localTreesDirectory = paste0("All_BEAST_RRW_analyses/",variants[h],"/",gsub("\\.trees","_ext",files[i]))
				if (!file.exists(paste0(localTreesDirectory,"/TreeExtractions_1.csv")))
					{
						taxa = read.nexus(paste0("All_BEAST_RRW_analyses/",variants[h],"/",files[i]))$tip.label
						mostRecentSamplingDatum = max(metadata[which(metadata[,"trait"]%in%taxa$tip.label),"collection_date"])
						burnIn = round(length(read.nexus(paste0("All_BEAST_RRW_analyses/",variants[h],"/",files[i])))/10)+1
						allTrees = scan(paste0("All_BEAST_RRW_analyses/",variants[h],"/",files[i]), what="", sep="\n", quiet=T, blank.lines.skip=F)
						treeExtractions(localTreesDirectory, allTrees, burnIn, randomSampling, nberOfTreesToSample, mostRecentSamplingDatum, coordinateAttributeName, nberOfCores)
					}
			}
	}
source("MCC_tree_extractions.r")
for (h in 1:length(variants))
	{
		metadata = read.table(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.txt"), head=T)
		files = list.files(paste0("All_BEAST_RRW_analyses/",variants[h],"/")); files = files[which(grepl(".trees",files))]
		for (i in 1:length(files))
			{
				allTrees = scan(paste0("All_BEAST_RRW_analyses/",variants[h],"/",files[i]), what="", sep="\n", quiet=T, blank.lines.skip=F)
				indices = which(grepl("tree STATE_",allTrees)); indices = indices[(round(length(indices)/10)+1):length(indices)]
				interval = floor(length(indices)/(nberOfExtractionFiles-1))
				indices = indices[seq((length(indices)-(interval*(nberOfExtractionFiles-1))), length(indices), interval)]
				index = which(allTrees=="\t\t;")[length(which(allTrees=="\t\t;"))]
				file1 = gsub(".trees","_tmp.trees",files[i]); write(c(allTrees[c(1:index,indices)],"End;"), file1)
				file2 = paste0("All_BEAST_RRW_analyses/",variants[h],"/",gsub(".trees",".tree",files[i]))
				system(paste0("/Applications/BEAST_1/BEAST_1104/bin/treeannotator -burninTrees 0 -heights keep ",file1," ",file2), ignore.stdout=F, ignore.stderr=F)
				file.remove(file1); file2 = paste0("All_BEAST_RRW_analyses/",variants[h],"/",gsub(".trees",".tree",files[i]))
				tree = readAnnotatedNexus(file2); mostRecentSamplingDatum = max(metadata[which(metadata[,"trait"]%in%tree$tip.label),"collection_date"])
				tab = MCC_tree_extractions(tree, mostRecentSamplingDatum)
				write.csv(tab, paste0("All_BEAST_RRW_analyses/",variants[h],"/",gsub(".trees",".csv",files[i])), row.names=F, quote=F)
			}
	}
for (h in 1:length(variants))
	{
		files = list.files(paste0("All_BEAST_RRW_analyses/",variants[h],"/")); files = files[which(grepl(".trees",files))]
		for (i in 1:length(files))
			{
				tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/",gsub("\\.trees","\\.csv",files[i])), head=T)
				cladeIDs = matrix(nrow=dim(tab)[1], ncol=1); colnames(cladeIDs) = "cladeID"
				cladeIDs[,"cladeID"] = gsub("\\.trees","",unlist(strsplit(files[i],"_"))[2])
				if (i == 1)
					{
						all = cbind(tab, cladeIDs)
					}	else	{
						maxNodeID = max(all[,c("node1","node2")])
						tab[,c("node1","node2")] = tab[,c("node1","node2")]+maxNodeID
						all = rbind(all, cbind(tab,cladeIDs))
					}
			}
		write.csv(all, paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.csv"), row.names=F, quote=F)
		for (i in 1:nberOfExtractionFiles)
			{
				for (j in 1:length(files))
					{
						tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/",gsub("\\.trees","_ext",files[j]),"/TreeExtractions_",i,".csv"), head=T)
						cladeIDs = matrix(nrow=dim(tab)[1], ncol=1); colnames(cladeIDs) = "cladeID"
						cladeIDs[,"cladeID"] = gsub("\\.trees","",unlist(strsplit(files[j],"_"))[2])
						if (j == 1)
							{
								all = cbind(tab, cladeIDs)
							}	else	{
								maxNodeID = max(all[,c("node1","node2")])
								tab[,c("node1","node2")] = tab[,c("node1","node2")]+maxNodeID
								all = rbind(all, cbind(tab,cladeIDs))
							}
					}
				write.csv(all, paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeExtractions_",i,".csv"), row.names=F, quote=F)
			}
	}
for (h in 1:length(variants))
	{
		for (i in 0:nberOfExtractionFiles)
			{
				if (i == 0) tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.csv"), head=T)
				if (i != 0) tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeExtractions_",i,".csv"), head=T)
				tab$startRegion = as.character(sp::over(SpatialPoints(tab[,c("startLon","startLat")], crs(regions_wgs84)), regions_wgs84)[,"NAME_1"])
				tab$endRegion = as.character(sp::over(SpatialPoints(tab[,c("endLon","endLat")], crs(regions_wgs84)), regions_wgs84)[,"NAME_1"])
				tab$startProvince = as.character(sp::over(SpatialPoints(tab[,c("startLon","startLat")], crs(provinces_wgs84)), provinces_wgs84)[,"HASC_2"])
				tab$endProvince = as.character(sp::over(SpatialPoints(tab[,c("endLon","endLat")], crs(provinces_wgs84)), provinces_wgs84)[,"HASC_2"])
				tab$startPostCode = as.character(sp::over(SpatialPoints(tab[,c("startLon","startLat")], crs(postCodes_wgs84)), postCodes_wgs84)[,"nouveau_PO"])
				tab$endPostCode = as.character(sp::over(SpatialPoints(tab[,c("endLon","endLat")], crs(postCodes_wgs84)), postCodes_wgs84)[,"nouveau_PO"])
				if (i == 0) write.csv(tab, paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.csv"), row.names=F, quote=F)
				if (i != 0) write.csv(tab, paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeExtractions_",i,".csv"), row.names=F, quote=F)
			}
	}

# 4. Estimating the p1 and p2 metrics to caracterise the dynamics of introduction into Belgium

minYear = 9999; maxYear = -9999
for (h in 1:length(variants))
	{
		tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.csv"), head=T)
		if (minYear > min(tab[,"startYear"])) minYear = min(tab[,"startYear"])
		if (maxYear < max(tab[,"endYear"])) maxYear = max(tab[,"endYear"])
	}
nberOfDays = as.numeric(date_decimal(maxYear)-date_decimal(minYear))
timeSlices = nberOfDays; timePoints = seq(minYear,maxYear,(maxYear-minYear)/timeSlices)
mat1s = list(); mat2s = list(); mat3s = list(); mat4s = list()
for (h in 1:length(variants))
	{
		mat1a = matrix(nrow=timeSlices, ncol=1) # p2: evolution of the ratio between the number of circulating clusters and lineages (branches)
		mat2a = matrix(nrow=timeSlices, ncol=1) # p1a: evolution of the averaged proportion of circulating lineages belonging to the same cluster
		mat3a = matrix(nrow=timeSlices, ncol=1) # p1b: evolution of the probability that two circulating lineages drawn at random belong to the same cluster
		mat4a = matrix(nrow=timeSlices, ncol=1) # evolution of the averaged duration since cluster TMRCA
		tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.csv"), head=T)
		for (j in 2:length(timePoints))
			{
				sub = tab[which((tab[,"startYear"]<timePoints[j-1])&(tab[,"endYear"]>timePoints[j])),]
				circulatingClades = sub[,"cladeID"]; mat1a[j-1,1] = length(unique(circulatingClades))/dim(sub)[1]
				if (length(circulatingClades) != 0)
					{
						mat2a[j-1,1] = mean(table(circulatingClades))/dim(sub)[1]
						mat3a[j-1,1] = sum((table(circulatingClades)/dim(sub)[1])^2)
						tMRCAs = rep(NA, length(circulatingClades))
						for (k in 1:length(tMRCAs))
							{
								tMRCAs[k] = min(tab[which(tab[,"cladeID"]==circulatingClades[k]),"startYear"])
							}
						mat4a[j-1,1] = mean(c(timePoints[j-1],timePoints[j]))-mean(tMRCAs)
					}	else	{
						mat2a[j-1,1] = 0; mat4a[j-1,1] = NA
					}
			}
		mat1b = matrix(nrow=timeSlices, ncol=4); colnames(mat1b) = c("time","median","lower95hpd","higher95hpd")
		mat2b = matrix(nrow=timeSlices, ncol=4); colnames(mat2b) = c("time","median","lower95hpd","higher95hpd")
		mat3b = matrix(nrow=timeSlices, ncol=4); colnames(mat3b) = c("time","median","lower95hpd","higher95hpd")
		mat4b = matrix(nrow=timeSlices, ncol=4); colnames(mat4b) = c("time","median","lower95hpd","higher95hpd")
		for (i in 1:dim(mat1b)[1])
			{
				mat1b[i,"time"] = mean(c(timePoints[i],timePoints[i+1])); mat1b[i,"median"] = median(mat1a[i,],na.rm=T)
				mat1b[i,c("lower95hpd","higher95hpd")] = HDInterval::hdi(mat1a[i,])[1:2]
				mat2b[i,"time"] = mean(c(timePoints[i],timePoints[i+1])); mat2b[i,"median"] = median(mat2a[i,],na.rm=T)
				mat2b[i,c("lower95hpd","higher95hpd")] = HDInterval::hdi(mat2a[i,])[1:2]
				mat3b[i,"time"] = mean(c(timePoints[i],timePoints[i+1])); mat3b[i,"median"] = median(mat3a[i,],na.rm=T)
				mat3b[i,c("lower95hpd","higher95hpd")] = HDInterval::hdi(mat3a[i,])[1:2]
				mat4b[i,"time"] = mean(c(timePoints[i],timePoints[i+1])); mat4b[i,"median"] = median(mat4a[i,],na.rm=T)
				mat4b[i,c("lower95hpd","higher95hpd")] = HDInterval::hdi(mat4a[i,])[1:2]
			}
		# N.B.: logical to do not observe variations among trees as the phylogeographic analysis was conducted on a fixed tree topology
		mat1c = matrix(nrow=timeSlices, ncol=2); mat2c = matrix(nrow=timeSlices, ncol=2); mat3c = matrix(nrow=timeSlices, ncol=2); mat4c = matrix(nrow=timeSlices, ncol=2)
		colnames(mat1c) = c("time","sliddingW7d"); colnames(mat2c) = c("time","sliddingW7d"); colnames(mat3c) = c("time","sliddingW7d"); colnames(mat4c) = c("time","sliddingW7d")
		for (i in 8:(dim(mat1c)[1]-7))
			{
				indices = seq(i-7,i+7)
				mat1c[i,"time"] = mat1b[i,"time"]; mat1c[i,"sliddingW7d"] = mean(mat1b[indices,"median"],na.rm=T)
				mat2c[i,"time"] = mat2b[i,"time"]; mat2c[i,"sliddingW7d"] = mean(mat2b[indices,"median"],na.rm=T)
				mat3c[i,"time"] = mat3b[i,"time"]; mat3c[i,"sliddingW7d"] = mean(mat3b[indices,"median"],na.rm=T)
				mat4c[i,"time"] = mat4b[i,"time"]; mat4c[i,"sliddingW7d"] = mean(mat4b[indices,"median"],na.rm=T)
			}
		mat1c = mat1c[-which(is.na(mat1c[,"time"])),]; mat2c = mat2c[-which(is.na(mat2c[,"time"])),]; 
		mat3c = mat3c[-which(is.na(mat3c[,"time"])),]; mat4c = mat4c[-which(is.na(mat4c[,"time"])),]
		mat1s[[h]] = mat1c; mat2s[[h]] = mat2c; mat3s[[h]] = mat3c; mat4s[[h]] = mat4c
	}

# 5. Computing geographic distances, connectivity and mobility metrics between post codes/provinces

worldPop_raster = raster("2020_worldPop_rast.tif"); friction_raster = raster("2015_friction_raster.tif")
null_raster = friction_raster; null_raster[!is.na(friction_raster[])] = 1

	# 5.1. Computing the human population centroid point of each administrative area

postCode_population_centroids = matrix(nrow=length(postCodes_lam08@polygons), ncol=2)
for (i in 1:length(postCodes_lam08@polygons))
	{
		maxArea = 0; polIndex = 0
		for (j in 1:length(postCodes_lam08@polygons[[i]]@Polygons))
			{
				if (maxArea < postCodes_lam08@polygons[[i]]@Polygons[[j]]@area)
					{
						maxArea = postCodes_lam08@polygons[[i]]@Polygons[[j]]@area; polIndex = j
					}
			}
		pol = postCodes_lam08@polygons[[i]]@Polygons[[polIndex]]
		p = Polygon(pol@coords); ps = Polygons(list(p),1); sps = SpatialPolygons(list(ps))
		pol = sps; proj4string(pol) = postCodes_lam08@proj4string
		points = spsample(pol, 10000, type="random")@coords
		points = data.frame(lon=as.numeric(points[,1]), lat=as.numeric(points[,2]))
		coordinates(points) = c("lon", "lat")
		proj4string(points) = postCodes_lam08@proj4string
		points = spTransform(points, crs(friction_raster))@coords
		popVals = raster::extract(worldPop_raster, points)
		points = points[which(!is.na(popVals)),]; popVals = popVals[which(!is.na(popVals))]
		indices = sample(c(1:dim(points)[1]), 1000, prob=popVals/sum(popVals))
		postCode_population_centroids[i,] = cbind(mean(points[indices,1]),mean(points[indices,2]))
	}
province_population_centroids = matrix(nrow=length(provinces_wgs84@polygons), ncol=2)
for (i in 1:length(provinces_wgs84@polygons))
	{
		maxArea = 0; polIndex = 0
		for (j in 1:length(provinces_wgs84@polygons[[i]]@Polygons))
			{
				if (maxArea < provinces_wgs84@polygons[[i]]@Polygons[[j]]@area)
					{
						maxArea = provinces_wgs84@polygons[[i]]@Polygons[[j]]@area; polIndex = j
					}
			}
		pol = provinces_wgs84@polygons[[i]]@Polygons[[polIndex]]
		p = Polygon(pol@coords); ps = Polygons(list(p),1); sps = SpatialPolygons(list(ps))
		pol = sps; proj4string(pol) = provinces_wgs84@proj4string
		points = spsample(pol, 10000, type="random")@coords
		points = data.frame(lon=as.numeric(points[,1]), lat=as.numeric(points[,2]))
		popVals = raster::extract(worldPop_raster, points)
		points = points[which(!is.na(popVals)),]; popVals = popVals[which(!is.na(popVals))]
		indices = sample(c(1:dim(points)[1]), 1000, prob=popVals/sum(popVals))
		province_population_centroids[i,] = cbind(mean(points[indices,1]),mean(points[indices,2]))
	}

	# 5.2. Generating a matrix of geographic distances between administrative areas

geographic_distances = rdist.earth(postCode_population_centroids, postCode_population_centroids, miles=F)
colnames(geographic_distances) = postCodes_lam08@data[,"nouveau_PO"]
write.csv(geographic_distances, "Admin_pairwise_matrices/Post_codes/Geographic_distance.csv", row.names=F, quote=F)
geographic_distances = rdist.earth(province_population_centroids, province_population_centroids, miles=F)
colnames(geographic_distances) = provinces_wgs84@data[,"HASC_2"]
write.csv(geographic_distances, "Admin_pairwise_matrices/Provinces/Geographic_distance.csv", row.names=F, quote=F)

	# 5.3. Using circuit theory to compute a connectivity metric between administrative areas

kS = c(10,100,1000,10000,100000,1000000); options(scipen=9)
connectivity_measures = circuitscape1(null_raster, postCode_population_centroids, neighbours=8, printingProgression=T)
colnames(connectivity_measures) = postCodes_lam08@data[,"nouveau_PO"]
write.csv(connectivity_measures, "Admin_pairwise_matrices/Post_codes/Null_raster_metric.csv", row.names=F, quote=F)
connectivity_measures = circuitscape1(friction_raster, postCode_population_centroids, neighbours=8, printingProgression=F)
colnames(connectivity_measures) = postCodes_lam08@data[,"nouveau_PO"]
write.csv(connectivity_measures, "Admin_pairwise_matrices/Post_codes/Connectivity_metric.csv", row.names=F, quote=F)
connectivity_measures = circuitscape1(null_raster, province_population_centroids, neighbours=8, printingProgression=T)
colnames(connectivity_measures) = provinces_wgs84@data[,"HASC_2"]
write.csv(connectivity_measures, "Admin_pairwise_matrices/Provinces/Null_raster_metric.csv", row.names=F, quote=F)
connectivity_measures = circuitscape1(friction_raster, province_population_centroids, neighbours=8, printingProgression=T)
colnames(connectivity_measures) = provinces_wgs84@data[,"HASC_2"]
write.csv(connectivity_measures, "Admin_pairwise_matrices/Provinces/Connectivity_metric.csv", row.names=F, quote=F)
for (k in kS)
	{
		r = friction_raster; r[] = ((r[]/max(r[],na.rm=T))*k)+1; names(r) = paste0("friction_k",k); envVariable = r
		connectivity_measures = circuitscape1(envVariable, postCode_population_centroids, neighbours=8, printingProgression=F)
		colnames(connectivity_measures) = postCodes_lam08@data[,"nouveau_PO"]
		write.csv(connectivity_measures, paste0("Admin_pairwise_matrices/Post_codes/Connectivity_k",k,".csv"), row.names=F, quote=F)
		connectivity_measures = circuitscape1(envVariable, province_population_centroids, neighbours=8, printingProgression=T)
		colnames(connectivity_measures) = provinces_wgs84@data[,"HASC_2"]
		write.csv(connectivity_measures, paste0("Admin_pairwise_matrices/Provinces/Connectivity_k",k,".csv"), row.names=F, quote=F)
	}
if (showingPlots)
	{
		dev.new(width=5, height=4); par(oma=c(0,0,0,0), mar=c(0,0,0,0))
		plot(coordinates(postCodes_lam08), pch=16, col=rgb(222,67,39,80,maxColorValue=255), axes=F, ann=F)
		points(coordinates(postCodes_lam08), pch=1, col=rgb(222,67,39,255,maxColorValue=255), lwd=0.2)
		connectivity_measures = read.csv("Admin_pairwise_matrices/Post_codes/Connectivity_metric.csv", head=T)
		postCodes_lam08_mds_coords = cmdscale(connectivity_measures, eig=T, k=2)$points
		dev.new(width=5, height=4); par(oma=c(0,0,0,0), mar=c(0,0,0,0))
		plot(postCodes_lam08_mds_coords, pch=16, col=rgb(222,67,39,80,maxColorValue=255), axes=F, ann=F)
		points(postCodes_lam08_mds_coords, pch=1, col=rgb(222,67,39,255,maxColorValue=255), lwd=0.2)
	}

	# 5.4. Defining, for each VOC, the time window during which it was dominant

metadata_list = list()
for (h in 1:length(variants))
	{
		tsv = paste0("All_preliminary_DTA_runs/",variants[h],"/",variants[h],"_BE_9X_DTA.tsv")
		tab = read.table(tsv, head=T, sep="\t", quote="", comment.char="")
		tab$date = as.Date(date_decimal(tab[,"collection_date"]))
		tab$week = as.Date(cut(tab[,"date"], breaks="week", start.on.monday=TRUE))
		metadata_list[[h]] = tab
	}
weeks = sort(unique(do.call(c, lapply(metadata_list, function(x) x[,"week"]))))
weekly_counts = matrix(0, nrow=length(weeks), ncol=length(variants))
row.names(weekly_counts) = as.character(weeks); colnames(weekly_counts) = variants
for (h in 1:length(variants))
	{
		counts = table(metadata_list[[h]][,"week"])
		weekly_counts[names(counts),h] = as.numeric(counts)
	}
weekly_proportions = weekly_counts/apply(weekly_counts, 1, sum)
dominance_windows = matrix(nrow=length(variants), ncol=2); row.names(dominance_windows) = variants
colnames(dominance_windows) = c("startDate","endDate"); dominance_windows = as.data.frame(dominance_windows)
dominance_windows$startDate = as.Date(NA); dominance_windows$endDate = as.Date(NA)
for (h in 1:length(variants)) # longest run of consecutive weeks during which the VOC represents >50% of the sampled sequences
	{
		dominant = weekly_proportions[,h] > 0.5; runs = rle(dominant)
		indices = which((runs$values == TRUE)&(runs$lengths == max(runs$lengths[runs$values==TRUE])))[1]
		first_week = ifelse(indices == 1, 1, sum(runs$lengths[1:(indices-1)])+1)
		last_week = first_week+runs$lengths[indices]-1
		dominance_windows[h,"startDate"] = weeks[first_week]; dominance_windows[h,"endDate"] = weeks[last_week]+6
	}
sampling_windows = matrix(nrow=length(variants), ncol=2); row.names(sampling_windows) = variants
colnames(sampling_windows) = c("startDate","endDate"); sampling_windows = as.data.frame(sampling_windows)
sampling_windows$startDate = as.Date(NA); sampling_windows$endDate = as.Date(NA)
for (h in 1:length(variants)) # alternative (sensitivity) definition: the entire sampling period of the VOC
	{
		sampling_windows[h,"startDate"] = min(metadata_list[[h]][,"date"]); sampling_windows[h,"endDate"] = max(metadata_list[[h]][,"date"])
	}
print(dominance_windows); print(sampling_windows)

	# 5.5. Comparing the number of reported cases and the human population size of each municipality

worldPop_raster = raster("2020_worldPop_rast.tif"); nis5Codes = nis5Codes_wgs84@data[,"NISCode"]
municipality_metrics = matrix(nrow=length(nis5Codes), ncol=1+(2*length(variants)))
row.names(municipality_metrics) = nis5Codes; colnames(municipality_metrics) = c("population",paste0("cases_",variants),paste0("censored_",variants))
municipality_metrics[,"population"] = exactextractr::exact_extract(worldPop_raster, nis5Codes_wgs84, "sum", progress=F)
cases_data = read.csv("Cases_municipalities.csv", head=T); cases_data = cases_data[which(!is.na(cases_data[,"NIS5"])),]
cases_dates = as.Date(cases_data[,"DATE"]); cases_values = suppressWarnings(as.numeric(cases_data[,"CASES"]))
censored_values = c(1,2.5,4) # each suppressed record ("<5") is an integer within [1,4] (minimum reported value = 5)
spearman_correlations = matrix(nrow=length(variants), ncol=length(censored_values))
row.names(spearman_correlations) = variants; colnames(spearman_correlations) = paste0("CV",censored_values)
for (h in 1:length(variants))
	{
		indices1 = which((cases_dates>=dominance_windows[h,"startDate"])&(cases_dates<=dominance_windows[h,"endDate"]))
		recorded_codes = as.character(cases_data[indices1,"NIS5"]); values = cases_values[indices1]
		case_counts = matrix(nrow=length(nis5Codes), ncol=length(censored_values))
		row.names(case_counts) = nis5Codes; colnames(case_counts) = paste0("CV",censored_values)
		censored_proportions = rep(NA, length(nis5Codes))
		for (i in 1:length(nis5Codes))
			{
				indices2 = which(recorded_codes==nis5Codes[i]); vS = values[indices2]
				censored_proportions[i] = sum(is.na(vS))/length(vS)
				for (k in 1:length(censored_values))
					{
						vS2 = vS; vS2[which(is.na(vS2))] = censored_values[k]; case_counts[i,k] = sum(vS2)
					}
			}
		municipality_metrics[,paste0("cases_",variants[h])] = case_counts[,"CV2.5"] # central estimate
		municipality_metrics[,paste0("censored_",variants[h])] = censored_proportions
		for (k in 1:length(censored_values))
			{
				spearman_correlations[h,k] = cor(case_counts[,k], municipality_metrics[,"population"], method="spearman")
			}
		cat(variants[h]," (",as.character(dominance_windows[h,"startDate"]),"-",as.character(dominance_windows[h,"endDate"]),"): ",sep="")
		cat("rS = ",round(spearman_correlations[h,"CV2.5"],3)," [",round(min(spearman_correlations[h,]),3),", ",round(max(spearman_correlations[h,]),3),"]\n",sep="")
	}
		# Alpha (04-01-2021 to 27-06-2021): rS = 0.906 [0.898-0.909]; Delta (28-06-2021 to 19-12-2021): rS = 0.957 [0.956-0.957]
		# O-BA1 (20-12-2021 to 17-04-2022): rS = 0.968 [0.967-0.968]; N.B.: the imputation of the suppressed records has almost no impact on the rank-based correlation
	
	# 5.6. Generating, for each VOC, mobility metric matrices between administrative areas

		# 5.6.1. When considering the post code areas

postCodeIDs = as.character(postCodes_lam08@data[,"nouveau_PO"]); columns = c("Date","start_lat","start_lon","end_lat","end_lon","n_crisis")
flow_FB = data.table::fread("Mobility_data_Facebook/FB_movement_among_tiles/FB_daily_8hr_flows_tiles_2020_22.csv", select=columns, data.table=F, showProgress=F)
unique_dates = unique(flow_FB[,"Date"]); flow_FB_dates = as.Date(unique_dates)[match(flow_FB[,"Date"], unique_dates)]
keys1 = (round(flow_FB[,"start_lat"]*10000)*1000000)+round(flow_FB[,"start_lon"]*10000) # one exact numeric key per tile
keys2 = (round(flow_FB[,"end_lat"]*10000)*1000000)+round(flow_FB[,"end_lon"]*10000); tile_keys = unique(c(unique(keys1),unique(keys2)))
tile_keys = tile_keys[which(!is.na(tile_keys))] # one record (2021-02-21, 08:00) has no coordinates at all
tile_coordinates = matrix(nrow=length(tile_keys), ncol=2); colnames(tile_coordinates) = c("longitude","latitude")
for (s in 1:2) # recovering the coordinates of each tile, from the origin and then the destination columns
 	{
		if (s == 1) { keys = keys1; lon = "start_lon"; lat = "start_lat" }
		if (s == 2) { keys = keys2; lon = "end_lon"; lat = "end_lat" }
		indices = match(tile_keys, keys); selected = which((!is.na(indices))&(is.na(tile_coordinates[,"longitude"])))
		tile_coordinates[selected,"longitude"] = flow_FB[indices[selected],lon]
		tile_coordinates[selected,"latitude"] = flow_FB[indices[selected],lat]
	}
tiles = SpatialPoints(tile_coordinates[,c("longitude","latitude")], crs(postCodes_wgs84))
tile_post_codes = as.character(sp::over(tiles, postCodes_wgs84)[,"nouveau_PO"])
tile_indices = match(tile_post_codes, postCodeIDs) # NA for the tiles not falling within a Belgian post code area
index1 = tile_indices[match(keys1, tile_keys)]; index2 = tile_indices[match(keys2, tile_keys)]
stayers = (keys1==keys2); recorded = !is.na(flow_FB[,"n_crisis"]); excludingStayers = TRUE
censored_values = c(1,5,9) # each suppressed record is an integer within [1,9] (minimum observed "n_crisis" = 10)
for (h in 1:length(variants))
	{
		selected = ((flow_FB_dates >= dominance_windows[h,"startDate"])&(flow_FB_dates <= dominance_windows[h,"endDate"]))&(!is.na(index1))&(!is.na(index2))
		if (excludingStayers) selected = (selected)&(!stayers)
		indices1 = which((selected)&(recorded)); indices2 = which((selected)&(!recorded))
		recorded_flows = as.matrix(Matrix::sparseMatrix(i=index1[indices1], j=index2[indices1], x=flow_FB[indices1,"n_crisis"],
														dims=c(length(postCodeIDs),length(postCodeIDs))))
		censored_records = as.matrix(Matrix::sparseMatrix(i=index1[indices2], j=index2[indices2], x=rep(1,length(indices2)),
														  dims=c(length(postCodeIDs),length(postCodeIDs))))
		colnames(recorded_flows) = postCodeIDs; colnames(censored_records) = postCodeIDs
		write.csv(recorded_flows, paste0("Admin_pairwise_matrices/Post_codes/FB_recorded_flows_",h,".csv"), row.names=F, quote=F)
		write.csv(censored_records, paste0("Admin_pairwise_matrices/Post_codes/FB_censored_flows_",h,".csv"), row.names=F, quote=F)
		for (k in 1:length(censored_values)) # lower bound, central estimate, and upper bound on the mobility metric
			{
				mobility_metric = recorded_flows+(censored_values[k]*censored_records)
				colnames(mobility_metric) = postCodeIDs
				write.csv(mobility_metric, paste0("Admin_pairwise_matrices/Post_codes/FB_mobility_m_CV",censored_values[k],"_",h,".csv"), row.names=F, quote=F)
			}
		uncertainty = sum(9*censored_records)/sum(recorded_flows+(9*censored_records)) # share of the volume that is suppressed
		print(c(variants[h], sum(recorded_flows), sum(censored_records), round(uncertainty,2)))
	}

		# 5.6.2. When considering the province areas

provinceIDs = as.character(provinces_wgs84@data[,"HASC_2"]); columns = c("Date","start_GID_3","end_GID_3","n_crisis")
flow_FB = data.table::fread("Mobility_data_Facebook/Administrative_regions.csv", select=columns, data.table=F, showProgress=F)
unique_dates = unique(flow_FB[,"Date"]); flow_FB_dates = as.Date(unique_dates)[match(flow_FB[,"Date"], unique_dates)]
arrondissements = raster::shapefile("Mobility_data_Facebook/GAMD_shapefiles_Belgium/GADM_BEL_3.shp")
arrondissementIDs = as.character(arrondissements@data[,"GID_3"]) # 43 arrondissements, all reported in the flow file
arrondissement_provinces = provinceIDs[match(as.character(arrondissements@data[,"GID_2"]), as.character(provinces_wgs84@data[,"GID_2"]))]
arrondissement_indices = match(arrondissement_provinces, provinceIDs) # 1 to 8 arrondissements per province
index1 = arrondissement_indices[match(flow_FB[,"start_GID_3"], arrondissementIDs)]
index2 = arrondissement_indices[match(flow_FB[,"end_GID_3"], arrondissementIDs)] # no NA here: the file only reports Belgian polygons
stayers = (flow_FB[,"start_GID_3"]==flow_FB[,"end_GID_3"]); recorded = !is.na(flow_FB[,"n_crisis"]); excludingStayers = TRUE
censored_values = c(1,5,9) # each suppressed record is an integer within [1,9] (minimum observed "n_crisis" = 10, as for the tiles)
for (h in 1:length(variants))
	{
		selected = ((flow_FB_dates >= dominance_windows[h,"startDate"])&(flow_FB_dates <= dominance_windows[h,"endDate"]))&(!is.na(index1))&(!is.na(index2))
		if (excludingStayers) selected = (selected)&(!stayers) # discarding the within-arrondissement movements
		indices1 = which((selected)&(recorded)); indices2 = which((selected)&(!recorded))
		recorded_flows = as.matrix(Matrix::sparseMatrix(i=index1[indices1], j=index2[indices1], x=flow_FB[indices1,"n_crisis"],
														dims=c(length(provinceIDs),length(provinceIDs))))
		censored_records = as.matrix(Matrix::sparseMatrix(i=index1[indices2], j=index2[indices2], x=rep(1,length(indices2)),
														  dims=c(length(provinceIDs),length(provinceIDs))))
		colnames(recorded_flows) = provinceIDs; colnames(censored_records) = provinceIDs
		write.csv(recorded_flows, paste0("Admin_pairwise_matrices/Provinces/FB_recorded_flows_",h,".csv"), row.names=F, quote=F)
		write.csv(censored_records, paste0("Admin_pairwise_matrices/Provinces/FB_censored_flows_",h,".csv"), row.names=F, quote=F)
		for (k in 1:length(censored_values)) # lower bound, central estimate, and upper bound on the mobility metric
			{
				mobility_metric = recorded_flows+(censored_values[k]*censored_records) # directed matrix (rows = origins, columns = destinations)
				colnames(mobility_metric) = provinceIDs
				write.csv(mobility_metric, paste0("Admin_pairwise_matrices/Provinces/FB_mobility_m_CV",censored_values[k],"_",h,".csv"), row.names=F, quote=F)
			}
		uncertainty = sum(9*censored_records)/sum(recorded_flows+(9*censored_records)) # share of the volume that is suppressed
		print(c(variants[h], sum(recorded_flows), sum(censored_records), round(uncertainty,4)))
	}

	# 5.7. Generating tables with all the distances connecting tip nodes (at the post code or province level)

for (h in 1:length(variants))
	{
		tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.csv"), head=T); tmp = tab
		distances = NULL; clade_IDs = unique(tab[,"cladeID"]); clade_IDs = clade_IDs[order(clade_IDs)]; indices = c()
		for (j in 1:length(clade_IDs))
			{
				sub = tab[which(tab[,"cladeID"]==clade_IDs[j]),]
				for (k in 2:dim(sub)[1])
					{
						for (l in 1:(k-1))
							{
								if ((!sub[k,"node2"]%in%sub[,"node1"])&(!sub[l,"node2"]%in%sub[,"node1"]))
									{
										index1 = which((tab[,"node2"]==sub[k,"node2"])&(tab[,"cladeID"]==clade_IDs[j]))
										index2 = which((tab[,"node2"]==sub[l,"node2"])&(tab[,"cladeID"]==clade_IDs[j]))
										indices = rbind(indices, cbind(index1,index2))
									}
							}
					}
			}
		distTree = matrix(nrow=dim(indices)[1], ncol=1)
		for (j in 1:dim(indices)[1])
			{
				index1 = indices[j,1]; index2 = indices[j,2]
				indices1 = index1; root = FALSE
				while (root == FALSE)
					{	
						if (tab[indices1[length(indices1)],"node1"]%in%tab[,"node2"])
							{
								indices1 = c(indices1, which(tab[,"node2"]==tab[indices1[length(indices1)],"node1"]))
							}	else	{
								root = TRUE
							}
					}
				indices2 = index2; root = FALSE
				while (root == FALSE)
					{	
						if (tab[indices2[length(indices2)],"node1"]%in%tab[,"node2"])
							{
								indices2 = c(indices2, which(tab[,"node2"]==tab[indices2[length(indices2)],"node1"]))
							}	else	{
								root = TRUE
							}
					}
				indices3 = indices1[which(indices1%in%indices2)]; patristic_dis = NULL
				if (length(indices3) == 0)
					{
						patristic_dis = sum(tab[c(indices1,indices2),"length"])
					}	else	{
						patristic_dis = sum(tab[c(indices1[which(!indices1%in%indices3)],indices2[which(!indices2%in%indices3)]),"length"])
					}
				distTree[j,1] = patristic_dis
			}
		geographic_distance = read.csv("Admin_pairwise_matrices/Post_codes/Geographic_distance.csv", head=T)
		geographic_dist = matrix(nrow=dim(indices)[1], ncol=1)
		for (j in 1:dim(indices)[1])
			{
				index1 = which(colnames(geographic_distance)==paste0("X",tab[indices[j,1],"endPostCode"]))
				index2 = which(colnames(geographic_distance)==paste0("X",tab[indices[j,2],"endPostCode"]))
				if ((length(index1) == 1)&(length(index2) == 1)) geographic_dist[j,1] = geographic_distance[index1,index2]
			}
		null_raster_index = read.csv("Admin_pairwise_matrices/Post_codes/Null_raster_metric.csv", head=T)
		null_raster_CS = matrix(nrow=dim(indices)[1], ncol=1)
		for (j in 1:dim(indices)[1])
			{
				index1 = which(colnames(null_raster_index)==paste0("X",tab[indices[j,1],"endPostCode"]))
				index2 = which(colnames(null_raster_index)==paste0("X",tab[indices[j,2],"endPostCode"]))
				if ((length(index1) == 1)&(length(index2) == 1)) null_raster_CS[j,1] = null_raster_index[index1,index2]
			}
		connectivity_CS_list = list(); kS = c(10,100,1000,10000,100000,1000000); options(scipen=9)
		for (i in 1:length(kS))
			{
				connectivity_index = read.csv(paste0("Admin_pairwise_matrices/Post_codes/Connectivity_k",kS[i],".csv"), head=T)
				connectivity_CS = matrix(nrow=dim(indices)[1], ncol=1)
				for (j in 1:dim(indices)[1])
					{
						index1 = which(colnames(connectivity_index)==paste0("X",tab[indices[j,1],"endPostCode"]))
						index2 = which(colnames(connectivity_index)==paste0("X",tab[indices[j,2],"endPostCode"]))
						if ((length(index1) == 1)&(length(index2) == 1)) connectivity_CS[j,1] = connectivity_index[index1,index2]
					}
				connectivity_CS_list[[i]] = connectivity_CS
			}
		mobility_index_1 = read.csv(paste0("Admin_pairwise_matrices/Post_codes/FB_mobility_m_CV1_",h,".csv")); mobility_1 = matrix(nrow=dim(indices)[1], ncol=1)
		mobility_index_5 = read.csv(paste0("Admin_pairwise_matrices/Post_codes/FB_mobility_m_CV5_",h,".csv")); mobility_5 = matrix(nrow=dim(indices)[1], ncol=1)
		mobility_index_9 = read.csv(paste0("Admin_pairwise_matrices/Post_codes/FB_mobility_m_CV9_",h,".csv")); mobility_9 = matrix(nrow=dim(indices)[1], ncol=1)
		for (j in 1:dim(indices)[1])
			{
				index1 = which(colnames(mobility_index_1)==paste0("X",tab[indices[j,1],"endPostCode"]))
				index2 = which(colnames(mobility_index_1)==paste0("X",tab[indices[j,2],"endPostCode"]))
				if ((length(index1) == 1)&(length(index2) == 1)) mobility_1[j,1] = mobility_index_1[index1,index2]+mobility_index_1[index2,index1]
				index1 = which(colnames(mobility_index_5)==paste0("X",tab[indices[j,1],"endPostCode"]))
				index2 = which(colnames(mobility_index_5)==paste0("X",tab[indices[j,2],"endPostCode"]))
				if ((length(index1) == 1)&(length(index2) == 1)) mobility_5[j,1] = mobility_index_5[index1,index2]+mobility_index_5[index2,index1]
				index1 = which(colnames(mobility_index_9)==paste0("X",tab[indices[j,1],"endPostCode"]))
				index2 = which(colnames(mobility_index_9)==paste0("X",tab[indices[j,2],"endPostCode"]))
				if ((length(index1) == 1)&(length(index2) == 1)) mobility_9[j,1] = mobility_index_9[index1,index2]+mobility_index_9[index2,index1]
			}
		distances = data.frame(tab[indices[,1],"cladeID"])
		distances$node1 = tab[indices[,1],"node2"]; distances$node2 = tab[indices[,2],"node2"]
		distances$postCode1 = tab[indices[,1],"endPostCode"]; distances$postCode2 = tab[indices[,2],"endPostCode"]
		distances$distTree = distTree[,1]; distances$geographic = geographic_dist[,1]
		distances$null_raster = null_raster_CS[,1]
		distances$connectivity_k10 = connectivity_CS_list[[1]][,1]; distances$connectivity_k100 = connectivity_CS_list[[2]][,1]
		distances$connectivity_k1000 = connectivity_CS_list[[3]][,1]; distances$connectivity_k10000 = connectivity_CS_list[[4]][,1]
		distances$connectivity_k100000 = connectivity_CS_list[[5]][,1]; distances$connectivity_k1000000 = connectivity_CS_list[[6]][,1]
		distances$mobility_1 = mobility_1[,1]; distances$mobility_5 = mobility_5[,1]; distances$mobility_9 = mobility_9[,1]
		colnames(distances) = c("cladeID","node1","node2","postCode1","postCode2","patristic","geographic","null_raster",
								"connectivity_k10","connectivity_k100","connectivity_k1000","connectivity_k10000","connectivity_k100000","connectivity_k1000000","mobility_1","mobility_5","mobility_9")
		write.csv(distances, paste0("All_BEAST_RRW_analyses/",variants[h],"/PostCodes.csv"), row.names=F, quote=F)
	}
for (h in 1:length(variants))
	{
		tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.csv"), head=T); tmp = tab
		distances = NULL; clade_IDs = unique(tab[,"cladeID"]); clade_IDs = clade_IDs[order(clade_IDs)]; indices = c()
		for (j in 1:length(clade_IDs))
			{
				sub = tab[which(tab[,"cladeID"]==clade_IDs[j]),]
				for (k in 2:dim(sub)[1])
					{
						for (l in 1:(k-1))
							{
								if ((!sub[k,"node2"]%in%sub[,"node1"])&(!sub[l,"node2"]%in%sub[,"node1"]))
									{
										index1 = which((tab[,"node2"]==sub[k,"node2"])&(tab[,"cladeID"]==clade_IDs[j]))
										index2 = which((tab[,"node2"]==sub[l,"node2"])&(tab[,"cladeID"]==clade_IDs[j]))
										indices = rbind(indices, cbind(index1,index2))
									}
							}
					}
			}
		distTree = matrix(nrow=dim(indices)[1], ncol=1)
		for (j in 1:dim(indices)[1])
			{
				index1 = indices[j,1]; index2 = indices[j,2]
				indices1 = index1; root = FALSE
				while (root == FALSE)
					{	
						if (tab[indices1[length(indices1)],"node1"]%in%tab[,"node2"])
							{
								indices1 = c(indices1, which(tab[,"node2"]==tab[indices1[length(indices1)],"node1"]))
							}	else	{
								root = TRUE
							}
					}
				indices2 = index2; root = FALSE
				while (root == FALSE)
					{	
						if (tab[indices2[length(indices2)],"node1"]%in%tab[,"node2"])
							{
								indices2 = c(indices2, which(tab[,"node2"]==tab[indices2[length(indices2)],"node1"]))
							}	else	{
								root = TRUE
							}
					}
				indices3 = indices1[which(indices1%in%indices2)]; patristic_dis = NULL
				if (length(indices3) == 0)
					{
						patristic_dis = sum(tab[c(indices1,indices2),"length"])
					}	else	{
						patristic_dis = sum(tab[c(indices1[which(!indices1%in%indices3)],indices2[which(!indices2%in%indices3)]),"length"])
					}
				distTree[j,1] = patristic_dis
			}
		geographic_distance = read.csv("Admin_pairwise_matrices/Provinces/Geographic_distance.csv", head=T)
		geographic_dist = matrix(nrow=dim(indices)[1], ncol=1)
		for (j in 1:dim(indices)[1])
			{
				index1 = which(colnames(geographic_distance)==paste0(tab[indices[j,1],"endProvince"]))
				index2 = which(colnames(geographic_distance)==paste0(tab[indices[j,2],"endProvince"]))
				if ((length(index1) == 1)&(length(index2) == 1)) geographic_dist[j,1] = geographic_distance[index1,index2]
			}
		null_raster_index = read.csv("Admin_pairwise_matrices/Provinces/Null_raster_metric.csv", head=T)
		null_raster_CS = matrix(nrow=dim(indices)[1], ncol=1)
		for (j in 1:dim(indices)[1])
			{
				index1 = which(colnames(null_raster_index)==paste0(tab[indices[j,1],"endProvince"]))
				index2 = which(colnames(null_raster_index)==paste0(tab[indices[j,2],"endProvince"]))
				if ((length(index1) == 1)&(length(index2) == 1)) null_raster_CS[j,1] = null_raster_index[index1,index2]
			}
		connectivity_CS_list = list(); kS = c(10,100,1000,10000,100000,1000000); options(scipen=9)
		for (i in 1:length(kS))
			{
				connectivity_index = read.csv(paste0("Admin_pairwise_matrices/Provinces/Connectivity_k",kS[i],".csv"), head=T)
				connectivity_CS = matrix(nrow=dim(indices)[1], ncol=1)
				for (j in 1:dim(indices)[1])
					{
						index1 = which(colnames(connectivity_index)==paste0(tab[indices[j,1],"endProvince"]))
						index2 = which(colnames(connectivity_index)==paste0(tab[indices[j,2],"endProvince"]))
						if ((length(index1) == 1)&(length(index2) == 1)) connectivity_CS[j,1] = connectivity_index[index1,index2]
					}
				connectivity_CS_list[[i]] = 	connectivity_CS
			}
		mobility_index_1 = read.csv(paste0("Admin_pairwise_matrices/Provinces/FB_mobility_m_CV1_",h,".csv")); mobility_1 = matrix(nrow=dim(indices)[1], ncol=1)
		mobility_index_5 = read.csv(paste0("Admin_pairwise_matrices/Provinces/FB_mobility_m_CV5_",h,".csv")); mobility_5 = matrix(nrow=dim(indices)[1], ncol=1)
		mobility_index_9 = read.csv(paste0("Admin_pairwise_matrices/Provinces/FB_mobility_m_CV9_",h,".csv")); mobility_9 = matrix(nrow=dim(indices)[1], ncol=1)
		for (j in 1:dim(indices)[1])
			{
				index1 = which(colnames(mobility_index_1)==paste0(tab[indices[j,1],"endProvince"]))
				index2 = which(colnames(mobility_index_1)==paste0(tab[indices[j,2],"endProvince"]))
				if ((length(index1) == 1)&(length(index2) == 1)) mobility_1[j,1] = mobility_index_1[index1,index2]+mobility_index_1[index2,index1]
				index1 = which(colnames(mobility_index_5)==paste0(tab[indices[j,1],"endProvince"]))
				index2 = which(colnames(mobility_index_5)==paste0(tab[indices[j,2],"endProvince"]))
				if ((length(index1) == 1)&(length(index2) == 1)) mobility_5[j,1] = mobility_index_5[index1,index2]+mobility_index_5[index2,index1]
				index1 = which(colnames(mobility_index_9)==paste0(tab[indices[j,1],"endProvince"]))
				index2 = which(colnames(mobility_index_9)==paste0(tab[indices[j,2],"endProvince"]))
				if ((length(index1) == 1)&(length(index2) == 1)) mobility_9[j,1] = mobility_index_9[index1,index2]+mobility_index_9[index2,index1]
			}
		distances = data.frame(tab[indices[,1],"cladeID"])
		distances$node1 = tab[indices[,1],"node2"]; distances$node2 = tab[indices[,2],"node2"]
		distances$province1 = tab[indices[,1],"endProvince"]; distances$province2 = tab[indices[,2],"endProvince"]
		distances$distTree = distTree[,1]; distances$geographic = geographic_dist[,1]
		distances$null_raster = null_raster_CS[,1]
		distances$connectivity_k10 = connectivity_CS_list[[1]][,1]; distances$connectivity_k100 = connectivity_CS_list[[2]][,1]
		distances$connectivity_k1000 = connectivity_CS_list[[3]][,1]; distances$connectivity_k10000 = connectivity_CS_list[[4]][,1]
		distances$connectivity_k100000 = connectivity_CS_list[[5]][,1]; distances$connectivity_k1000000 = connectivity_CS_list[[6]][,1]
		distances$mobility_1 = mobility_1[,1]; distances$mobility_5 = mobility_5[,1]; distances$mobility_9 = mobility_9[,1]
		colnames(distances) = c("cladeID","node1","node2","province1","province2","patristic","geographic","null_raster",
								"connectivity_k10","connectivity_k100","connectivity_k1000","connectivity_k10000","connectivity_k100000","connectivity_k1000000","mobility_1","mobility_5","mobility_9")
		write.csv(distances, paste0("All_BEAST_RRW_analyses/",variants[h],"/Provinces.csv"), row.names=F, quote=F)
	}

# 6. Estimating the weighted diffusion coefficent and isolation-by-distance (IBD) signal metrics

if (!file.exists("VOC_WDC_estimates.csv"))
	{
		WDC_estimates = matrix(nrow=nberOfExtractionFiles, ncol=length(variants)); colnames(WDC_estimates) = variants
		for (h in 1:length(variants))
			{
				for (i in 1:nberOfExtractionFiles)
					{
						tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeExtractions_",i,".csv"), head=T)
						if (!"geoDistance"%in%colnames(tab))
							{
								geoDistances = matrix(nrow=dim(tab)[1], ncol=1)
								for (j in 1:dim(tab)[1])
									{
										geoDistances[j,1] = rdist.earth(cbind(tab[j,"startLon"],tab[j,"startLat"]),
																	    cbind(tab[j,"endLon"],tab[j,"endLat"]), miles=F, R=NULL)
									}
								tab$geoDistance = geoDistances
								write.csv(tab, paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeExtractions_",i,".csv"), row.names=F, quote=F)
							}
					}
				WDCs = rep(NA, nberOfExtractionFiles)
				for (i in 1:nberOfExtractionFiles)
					{
						tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeExtractions_",i,".csv"), head=T)
						WDCs[i] = sum(tab[,"geoDistance"]^2)/(4*(sum(tab[,"length"]*365.25)))
					}
				WDC_estimates[,h] = WDCs; meanV = round(mean(WDCs)); hpd95 = round(HDInterval::hdi(WDCs))
				cat(variants[h],": ",meanV," km2/day [",hpd95[1],", ",hpd95[2],"]\n",sep="")
			}
		write.csv(WDC_estimates, "VOC_WDC_estimates.csv", row.names=F, quote=F)
	}	else	{
		WDC_estimates = read.csv("VOC_WDC_estimates.csv", head=T)
	}
for (h in 1:length(variants))
	{
		distances = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/PostCodes.csv"), head=T)
		dS1 = distances$patristic; dS2 = log(distances$geographic+1); IBD = cor(dS1, dS2, method="pearson")
		cat(variants[h],", IBD signal (r_P2): ",IBD,"\n",sep="") # Alpha: 0.178, Delta: 0.219, O-BA1: 0.133
	}

# 7. Estimating the Shannon entropy value (phylogenetic structure) associated with each province

entropies_list = list()
for (h in 1:length(variants))
	{
		entropies = matrix(nrow=nberOfExtractionFiles, ncol=dim(provinces_lam08@data)[1])
		for (i in 1:dim(provinces_lam08@data)[1])
			{
				province = provinces_lam08@data[i,"HASC_2"]
				for (j in 1:nberOfExtractionFiles)
					{
						tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeExtractions_",j,".csv"), head=T)
						tab[which(is.na(tab[,"startProvince"])),"startProvince"] = "outside"; tab[which(is.na(tab[,"endProvince"])),"endProvince"] = "outside"
						sub = tab[which((tab[,"startProvince"]==province)|(tab[,"endProvince"]==province)),]
						for (k in 1:dim(sub)[1])
							{
								if (sub[k,"startProvince"] != sub[k,"endProvince"]) sub[k,"length"] = sub[k,"length"]/2
							}
						if (dim(sub)[1] > 0)
							{			
								tt_total = sum(sub[,"length"])
								partitions = matrix(nrow=dim(sub)[1], ncol=1)
								roots = which(!sub[,"node1"]%in%sub[,"node2"])
								for (l in 1:length(roots))
									{
										partitions[roots[l],1] = l
									}
								while (sum(is.na(partitions[,1])) != 0)
									{
										for (l in 1:dim(partitions)[1])
											{
												if (is.na(partitions[l,1]))
													{
														ancestor = which(sub[,"node2"]==sub[l,"node1"])
														if (!is.na(partitions[ancestor,1]))
															{
																partitions[l,1] = partitions[ancestor,1]
															}
													}
											}
									}
								entropy = 0; n = length(unique(partitions[,1]))
								for (l in 1:n)
									{
										tt = sum(sub[which(partitions[,1]==l),"length"]); p = tt/tt_total
										entropy = entropy + (p*log(p))
									}
								entropies[j,i] = -entropy/log(n)
							}
					}
			}
		entropies_list[[h]] = entropies
	}
tab_entropies = as.data.frame(matrix(nrow=dim(provinces_lam08@data)[1]*3, ncol=8)); buffer = c()
colnames(tab_entropies) = c("province_ID","province_name","variant","colour1","colour2","median","95pHDP_lower","95pHDP_upper")
for (i in 1:dim(tab_entropies)[1])
	{
		tab_entropies[i,"province_ID"] = provinces_lam08@data[ceiling(i/3),"HASC_2"]
		tab_entropies[i,"province_name"] = provinces_lam08@data[ceiling(i/3),"NAME_2"]
		tab_entropies[i,"variant"] = variants[i-(ceiling(i/3)-1)*3]
		tab_entropies[i,"colour1"] = variantColours1[i-(ceiling(i/3)-1)*3]
		tab_entropies[i,"colour2"] = variantColours2[i-(ceiling(i/3)-1)*3]
	}

for (i in 1:dim(tab_entropies)[1])
	{
		index = which(provinces_lam08@data[,"HASC_2"]==tab_entropies[i,"province_ID"])
		tab_entropies[i,"median"] = median(entropies_list[[which(variants==tab_entropies[i,"variant"])]][,index])
		hpd95 = HDInterval::hdi(entropies_list[[which(variants==tab_entropies[i,"variant"])]][,index])
		tab_entropies[i,"95pHDP_lower"] = hpd95[1]; tab_entropies[i,"95pHDP_upper"] = hpd95[2]
	}
for (i in 1:dim(tab_entropies)[1])
	{
		buffer = rbind(buffer, tab_entropies[i,])
		if (floor(i/3) == (i/3))
			{
				empty_row = tab_entropies[i,]
				empty_row[1,"variant"] = NA; empty_row[1,"colour1"] = NA; empty_row[1,"colour2"] = NA
				empty_row[1,"median"] = 0; empty_row[1,"95pHDP_lower"] = 0; empty_row[1,"95pHDP_upper"] = 0
				buffer = rbind(buffer, empty_row)
			}
	}
tab_entropies = buffer

# 8. Visualising the introduction and dispersal statistics (and the size of the introduced clades)

pdf(paste0("Figure_2_NEW.pdf"), width=11, height=2.2) # dev.new(width=11, height=2.2)
par(oma=c(0,0,0,0), mar=c(3.7,4.5,0.5,0.5), mgp=c(1.2,0.2,0), lwd=0.4, col="gray30", col.axis="gray30", fg="gray30")
layout(matrix(c(1,1,1,2,2,3,3,3,3),1,9,byrow=T))
plot(mat3s[[1]], col=NA, axes=F, ann=F, ylim=c(0,1))
for (h in 1:length(variants)) # reporting p1b
	{
		vS = 1-mat3s[[h]][,2]; xx_l = c(mat3s[[h]][,1],rev(mat3s[[h]][,1])); yy_l = c(rep(1,dim(mat3s[[h]])[1]),rev(vS))
		polygon(xx_l, yy_l, col=variantColours2[h], border=0); lines(mat3s[[h]][,1], 1-mat3s[[h]][,2], lwd=1, col=variantColours1[h])
	}
for (h in 1:length(variants)) # reporting p2
	{
		lines(mat1s[[h]][,1], 1-mat1s[[h]][,2], lwd=1, col=variantColours1[h], lty=2)
	}
dates = c("2020-10-01","2021-03-01","2021-09-01","2022-03-01","2022-09-01"); ats = decimal_date(ymd(dates))
axis(side=1, cex.axis=1.1, lwd=0.4, lwd.tick=0.4, tck=-0.030, col="gray30", col.axis="gray30", mgp=c(0,0.45,0), at=ats, label=dates)
axis(side=2, cex.axis=1.1, lwd=0.4, lwd.tick=0.4, tck=-0.030, col="gray30", col.axis="gray30", mgp=c(1,0.55,0), at=seq(0,1,0.2),
	 label=c("1","0.8","0.6","0.4","0.2","0"))
title(ylab=expression("Proportions p"[1]*" and p"[2]*"     "), cex.lab=1.2, mgp=c(2.1,0,0), col.lab="gray30")
title(xlab="Time", cex.lab=1.2, mgp=c(2.2,0,0), col.lab="gray30")
mtext(expression(bold("A")), side=3, at=2020.76, line=-1.2, cex=1, col="gray30", adj=0)
WDC_estimates = read.csv("VOC_WDC_estimates.csv", head=T)
for (h in 1:length(variants))
	{
		if (h == 1) plot(density(WDC_estimates[,h]), col=NA, axes=F, ann=F, xlim=c(18,75), ylim=c(0,0.27))
		polygon(density(WDC_estimates[,h]), col=variantColours2[h], border=NA)
		lines(density(WDC_estimates[,h]), lwd=1, col=variantColours1[h])
	}
axis(side=1, cex.axis=1.1, lwd=0.4, lwd.tick=0.4, tck=-0.030, col="gray30", col.axis="gray30", mgp=c(0,0.50,0), at=seq(0,80,10))
axis(side=2, cex.axis=1.1, lwd=0.4, lwd.tick=0.4, tck=-0.030, col="gray30", col.axis="gray30", mgp=c(1,0.55,0), at=seq(0,0.5,0.1))
title(xlab=expression("Weighted diffusion coefficient (km"^2*"/day)           "), cex.lab=1.1, mgp=c(2.3,0,0), col.lab="gray30")
title(ylab="Density", cex.lab=1.2, mgp=c(2.1,0,0), col.lab="gray30")
mtext(expression(bold("B")), side=3, at=1, line=-1.2, cex=1, col="gray30", adj=0)
legend(x=34.5, y=0.28, variant_names, text.col="gray30", pch=16, pt.cex=2, col=variantColours2, box.lty=0, cex=1.3, x.intersp=0.9, y.intersp=1.0)
legend(x=34.5, y=0.28, variant_names, text.col=rgb(0,0,0,0), pch=1, pt.cex=2, col=variantColours1, box.lty=0, cex=1.3, pt.lwd=1, x.intersp=0.9, y.intersp=1.0)
plot(1:dim(tab_entropies)[1], tab_entropies[,"median"], col=NA, axes=F, xlab=NA, ylab=NA, xlim=c(1,42), ylim=c(0.67,0.95))
for (i in 1:dim(tab_entropies)[1])
	{
		x1 = i-0.45; x2 = i+0.45; y1 = tab_entropies[i,"95pHDP_lower"]; y2 = tab_entropies[i,"95pHDP_upper"]
		polygon(c(x1,x2,x2,x1), c(y1,y1,y2,y2), col=tab_entropies[i,"colour2"], border="gray30")
		x1 = i-0.41; x2 = i+0.41; y1 = tab_entropies[i,"median"]; y2 = tab_entropies[i,"median"]
		lines(c(x1,x2), cbind(y1,y2), lwd=1.5, col=tab_entropies[i,"colour1"])
	}
ats = seq(2,42,4); labels = tab_entropies[ats,"province_name"]
axis(side=1, cex.axis=1.1, lwd=0, lwd.tick=0, tck=0, col="gray30", col.axis="gray30", mgp=c(0,0.40,0), at=c(-2,dim(tab_entropies)[1]+2))
axis(side=1, cex.axis=1.3, lwd=0, lwd.tick=0, tck=-0.030, col="gray30", col.axis="gray30", mgp=c(0,0.70,0), las=2, at=ats, label=labels)
axis(side=2, cex.axis=1.1, lwd=0.4, lwd.tick=0.4, tck=-0.030, col="gray30", col.axis="gray30", mgp=c(1,0.55,0), at=seq(0.6,1.0,0.1))
title(ylab="Normalised Shannon entropy          ", cex.lab=1.2, mgp=c(2.0,0,0), col.lab="gray30")
mtext(expression(bold("C")), side=3, at=-7, line=-1.2, cex=1, col="gray30", adj=0)
dev.off()

# 9. Mapping the dispersal history of viral lineages inferred for each VOC (continuous analyses)

	# 9.1. Mapping the dispersal history of viral lineages inferred for each VOC using three snapshots

lambert_2008 = TRUE; plottingHPDregions = FALSE # using WGS84 coordinates if plotting HPD regions
cut_offs = list(); cut_off_names = list(); mccs = list(); polygons_list = list()
cut_offs[[1]] = decimal_date(ymd("2020-01-01","2021-03-01","2021-05-01","2021-08-01"))
cut_offs[[2]] = decimal_date(ymd("2020-01-01","2021-08-01","2021-11-01","2022-02-01"))
cut_offs[[3]] = decimal_date(ymd("2021-11-01","2022-01-01","2022-02-01","2022-05-01"))
cut_off_names[[1]] = c(NA,c("28/12/2020 - 28/02/2021","01/03/2021 - 30/04/2021","01/05/2021 - 31/07/2021"))
cut_off_names[[2]] = c(NA,c("05/04/2021 - 31/07/2021","01/08/2021 - 31/10/2021","01/11/2021 - 31/12/2021"))
cut_off_names[[3]] = c(NA,c("01/11/2021 - 31/12/2021","01/01/2022 - 31/01/2022","01/02/2022 - 30/04/2022"))
if (plottingHPDregions)
	{
		for (h in 1:length(variants))
			{
				mccs[[h]] = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.csv"), head=T)
				localTreesDirectory = paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext")
				percentage = 80; prob = percentage/100; precision = 1/(365/14); startDatum = min(mccs[[h]][,"startYear"])
				polygons_list[[h]] = suppressWarnings(spreadGraphic2(localTreesDirectory, nberOfExtractionFiles, prob, startDatum, precision))
			}
	}
minYears = rep(NA, length(variants)); maxYears = rep(NA, length(variants))
for (h in 1:length(variants))
	{
		mccs[[h]] = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.csv"), head=T)
		minYears[h] = min(mccs[[h]][,"startYear"]); maxYears[h] = max(mccs[[h]][,"endYear"])
	}
colourScale = rev(colorRampPalette(brewer.pal(11,"PuOr"))(141)[26:126]); cexNode = 0.7

pdf(paste0("Figure_S1_NEW.pdf"), width=11, height=9) # dev.new(width=11, height=9)
par(mfrow=c(3,3), oma=c(0,0,0,0), mar=c(0,0,0,0), lwd=0.4, col="gray30", col.axis="gray30", fg="gray30")
for (g in 1:length(variants))
	{
		mcc = mccs[[g]]; selectedBranches = 1:dim(mcc)[1]
		if (lambert_2008)
			{
				spatial_points_sf1 = st_as_sf(mcc[,c("startLon","startLat")], coords=c("startLon","startLat"), crs=wgs84)
				spatial_points_sf2 = st_transform(spatial_points_sf1, crs(postCodes_lam08))
				pts2 = as(spatial_points_sf2, "Spatial")@coords; mcc[,c("startLon","startLat")] = pts2[,1:2]
				spatial_points_sf1 = st_as_sf(mcc[,c("endLon","endLat")], coords=c("endLon","endLat"), crs=wgs84)
				spatial_points_sf2 = st_transform(spatial_points_sf1, crs(postCodes_lam08))
				pts2 = as(spatial_points_sf2, "Spatial")@coords; mcc[,c("endLon","endLat")] = pts2[,1:2]
			}
		startYears_indices = (((mcc[,"startYear"]-minYears[g])/(maxYears[g]-minYears[g]))*100)+1
		endYears_indices = (((mcc[,"endYear"]-minYears[g])/(maxYears[g]-minYears[g]))*100)+1
		startYears_colours = colourScale[startYears_indices]; endYears_colours = colourScale[endYears_indices]
		if (plottingHPDregions)
			{
				polygons = polygons_list[[g]]; polygons_colours = rep(NA, length(polygons_list[[g]]))
				for (i in 1:length(polygons))
					{
						date = as.numeric(names(polygons[[i]]))
						polygon_index = round((((date-minYears[g])/(maxYears[g]-minYears[g]))*100)+1)
						polygons_colours[i] = paste0(colourScale[polygon_index],"40")
					}
			}
		for (h in 2:length(cut_offs[[g]]))
			{
				if (lambert_2008 == TRUE) plot(provinces_lam08, col="gray90", border=NA, lwd=0.01)
				if (lambert_2008 == FALSE) plot(provinces_wgs84, col="gray90", border=NA, lwd=0.01)
				if (plottingHPDregions)
					{
						for (i in length(polygons):1)
							{
								pol_year = as.numeric(names(polygons[[i]]))
								if ((length(polygons[[i]]@polygons) > 0)&(pol_year >= cut_offs[[g]][h-1])&(pol_year < cut_offs[[g]][h]))
									{
										pol = polygons[[i]]; # pol = crop(pol, provinces_wgs84)
										plot(pol, axes=F, col=polygons_colours[i], add=T, border=NA)
									}
							}
					}
				if (lambert_2008 == FALSE)
					{
						plot(provinces_wgs84, col=NA, border="gray50", lwd=0.2, add=T)
						plot(provinces_wgs84, col=NA, border="gray50", lwd=0.6, add=T)
					}
				if (lambert_2008 == TRUE)
					{
						plot(provinces_lam08, col=NA, border="gray50", lwd=0.2, add=T)
						plot(provinces_lam08, col=NA, border="gray50", lwd=0.6, add=T)
					}
				for (i in selectedBranches)
					{
						if ((mcc[i,"endYear"] >= cut_offs[[g]][h-1])&(mcc[i,"endYear"] < cut_offs[[g]][h]))
							{
								curvedarrow(cbind(mcc[i,"startLon"],mcc[i,"startLat"]), cbind(mcc[i,"endLon"],mcc[i,"endLat"]), arr.length=0,
										    arr.width=0, lwd=0.2, lty=1, lcol="gray30", arr.col=NA, arr.pos=F, curve=0.1, dr=NA, endhead=F)
							}
					}
				for (i in rev(selectedBranches))
					{
						if ((!mcc[i,"node1"]%in%mcc[selectedBranches,"node2"])&(mcc[i,"startYear"] >= cut_offs[[g]][h-1])&(mcc[i,"startYear"] < cut_offs[[g]][h]))
							{
								points(mcc[i,"startLon"], mcc[i,"startLat"], pch=16, col=startYears_colours[i], cex=cexNode)
								points(mcc[i,"startLon"], mcc[i,"startLat"], pch=1, col="gray30", cex=cexNode, lwd=0.2)
							}
						if ((mcc[i,"endYear"] >= cut_offs[[g]][h-1])&(mcc[i,"endYear"] < cut_offs[[g]][h]))
							{
								points(mcc[i,"endLon"], mcc[i,"endLat"], pch=16, col=endYears_colours[i], cex=cexNode)
								points(mcc[i,"endLon"], mcc[i,"endLat"], pch=1, col="gray30", cex=cexNode, lwd=0.2)
							}
					}
				rast = raster(matrix(nrow=1, ncol=2)); rast[1] = minYears[[g]]; rast[2] = maxYears[[g]]
				if ((lambert_2008)&(g == 1)&(h == 2)) mtext(expression(bold("A")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
				if ((lambert_2008)&(g == 2)&(h == 2)) mtext(expression(bold("B")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
				if ((lambert_2008)&(g == 3)&(h == 2)) mtext(expression(bold("C")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
				if (variants[g] != "O-BA1")
					{
						selectedDates = c("2021-04-01","2021-07-01","2021-11-01","2022-03-01","2022-05-01")
						selectedLabels = c("01/04/2021","01/07/2021","01/11/2021","01/03/2022","01/05/2022")
					}	else	{
						selectedDates = c("2021-04-01","2021-07-01","2022-01-01","2022-03-01","2022-05-01")
						selectedLabels = c("01/04/2021","01/07/2021","01/01/2022","01/03/2022","01/05/2022")
					}
				ats = decimal_date(ymd(selectedDates)); labels = selectedLabels
				plot(rast, legend.only=T, add=T, col=colourScale, legend.width=0.5, legend.shrink=0.3, smallplot=c(0.04,0.52,0.08,0.10),
					 legend.args=list(text="", cex=0.8, line=0.3, col="gray30"), horizontal=T,
					 axis.args=list(cex.axis=1, lwd=0, lwd.tick=0.4, tck=-0.9, col.axis="gray30", line=0, mgp=c(0,0.5,0), at=ats, label=labels))
				if (lambert_2008 == TRUE)
					{
						mtext(variant_names[g], side=3, at=523000, line=-18.1, cex=1, col="gray30", adj=0)
						mtext(cut_off_names[[g]][h], side=3, at=523000, line=-19.8, cex=0.8, col="gray30", adj=0)
					}	else	{
						text = unlist(strsplit(cut_off_names[[g]][h]," "))
						mtext(text[1], side=3, at=3.37, line=-16.6, cex=0.8, col="gray30")
						mtext(text[2], side=3, at=3.37, line=-17.3, cex=0.8, col="gray30")
						mtext(text[3], side=3, at=3.37, line=-18.2, cex=0.8, col="gray30")	
					}
		    }
	}
dev.off()

	# 9.2. Preparation of the input files to generate some spread animations with spread.gl

for (h in 1:length(variants))
	{
		tab1 = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.csv"), head=T)
		tab2 = tab1[,c("length","startYear","endYear","startLat","startLon","endLat","endLon")]
		tab2$id = seq(1,dim(tab2)[1]); tab2$type = "Internal"; tab2[which(!tab1[,"node2"]%in%tab1[,"node1"]),"type"] = "External"
		tab2$startYear = gsub(" UTC","",date_decimal(tab2$startYear)); tab2$endYear = gsub(" UTC","",date_decimal(tab2$endYear))
		tab2 = tab2[,c("id","type","length","startYear","endYear","startLat","startLon","endLat","endLon")]
		colnames(tab2) = c("id","type","length","start_time","end_time","start_lat","start_lon","end_lat","end_lon")
		write.csv(tab2, paste0("All_BEAST_RRW_analyses/",variants[h],"/Spread_gl.csv"), row.names=F, quote=F)
	}

	# 9.3. Mapping the inferred dispersal history of all VOCs between Belgian provinces

transition_events_list = list()
for (h in 1:length(variants))
	{
		transition_events = matrix(0, nrow=dim(provinces_wgs84@data)[1], ncol=dim(provinces_wgs84@data)[1])
		for (i in 1:nberOfExtractionFiles)
			{
				tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeExtractions_",i,".csv"), head=T)
				tab = tab[which((!is.na(tab[,"startProvince"]))&(!is.na(tab[,"endProvince"]))),]
				for (j in 1:dim(provinces_wgs84@data)[1])
					{
						for (k in 1:dim(provinces_wgs84@data)[1])
							{
								n = sum((tab[,"startProvince"]==provinces_wgs84@data[j,"HASC_2"])&(tab[,"endProvince"]==provinces_wgs84@data[k,"HASC_2"]))
								transition_events[j,k] = transition_events[j,k] + n
							}
					}
			}
		transition_events_list[[h]] = transition_events/nberOfExtractionFiles
	}
minVals1 = 9999; minVals2 = 9999; maxVals1 = -9999; maxVals2 = -9999
for (h in 1:length(variants))
	{
		matrix_mean = transition_events_list[[h]]; mat = matrix_mean; diag(mat) = NA
		if (minVals1 > min(diag(matrix_mean))) minVals1 = min(diag(matrix_mean))
		if (maxVals1 < max(diag(matrix_mean))) maxVals1 = max(diag(matrix_mean))
		if (minVals2 > min(mat, na.rm=T)) minVals2 = min(mat, na.rm=T)
		if (maxVals2 < max(mat, na.rm=T)) maxVals2 = max(mat, na.rm=T)
	}
centroids = coordinates(provinces_lam08)

pdf(paste0("Figure_3_NEW1.pdf"), width=11, height=9/3) # dev.new(width=11, height=9/3)
par(mfrow=c(1,3), oma=c(0,0,0,0), mar=c(0,0,0,0), lwd=0.4, col="gray30", col.axis="gray30", fg="gray30")
multiplier1 = 500; multiplier2 = 2; multiplier3 = 0.1
for (h in 1:length(variants))
	{
		plot(provinces_lam08, col="gray95", border="gray50", lwd=0.8); mat = transition_events_list[[h]]
		points(centroids, cex=sqrt((multiplier1*((diag(mat)-minVals1)/(maxVals1-minVals1)))/pi), pch=16, col=variantColours2[h])
		for (i in 1:dim(centroids)[1])
			{
				for (j in 1:dim(centroids)[1])
					{
						LWD = (((mat[i,j]-minVals2)/(maxVals2-minVals2))*multiplier2)+0.2; arrow = 0
						curvedarrow(centroids[i,], centroids[j,], arr.length=arrow*1.3, arr.width=arrow, lwd=LWD, lty=1,
									lcol="black", arr.col=NA, arr.pos=0.5, curve=0.15, dr=NA, endhead=F, arr.type="none")
					}
			}
		if (h == 1) mtext(expression(bold("A")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
		if (h == 2) mtext(expression(bold("B")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
		if (h == 3) mtext(expression(bold("C")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
		if (h < 3) mtext(variant_names[h], side=3, at=523000, line=-13, cex=1, col="gray30", adj=0)
		if (h == 3) mtext("BA.1", side=3, at=523000, line=-13, cex=1, col="gray30", adj=0)
		cexs = sqrt((multiplier1*((c(800,400,200)-minVals1)/(maxVals1-minVals1)))/pi)
		points(rbind(cbind(545000,545000),cbind(590000,538000),cbind(622000,532000)), cex=cexs, pch=16, col=variantColours2[h])				
		text(rbind(cbind(545000,545000),cbind(590000,538000),cbind(622000,532000)), labels=c(800,400,200), cex=1.1, col="gray30", adj=c(0.5,0.5))
		LWD = (((10-minVals2)/(maxVals2-minVals2))*multiplier2)+0.2; arrow = 0 # (multiplier3*(10/maxVals2))+0.02
		curvedarrow(cbind(525000,603000), cbind(540000,603000), arr.length=arrow*1.3, arr.width=arrow, lwd=LWD, lty=1,
					lcol="gray30", arr.col="gray30", arr.pos=0.5, curve=0, dr=NA, endhead=F, arr.type="none")
		LWD = (((50-minVals2)/(maxVals2-minVals2))*multiplier2)+0.2; arrow = 0 # (multiplier3*(50/maxVals2))+0.02
		curvedarrow(cbind(525000,593000), cbind(540000,593000), arr.length=arrow*1.3, arr.width=arrow, lwd=LWD, lty=1,
					lcol="gray30", arr.col="gray30", arr.pos=0.5, curve=0, dr=NA, endhead=F, arr.type="none")
		LWD = (((200-minVals2)/(maxVals2-minVals2))*multiplier2)+0.2; arrow = 0 # (multiplier3*(200/maxVals2))+0.02
		curvedarrow(cbind(525000,583000), cbind(540000,583000), arr.length=arrow*1.3, arr.width=arrow, lwd=LWD, lty=1,
					lcol="gray30", arr.col="gray30", arr.pos=0.5, curve=0, dr=NA, endhead=F, arr.type="none")
		text(rbind(cbind(545000,603000),cbind(545000,593000)), labels=c(10,50), cex=1.1, col="gray30", adj=c(-0.1,0.4))
		text(cbind(545000,583000), labels=c("200 transitions"), cex=1.1, col="gray30", adj=c(0,0.5))
	}
dev.off()

	# 9.4. Mapping the Belgian regions for a small map embedded below panel A of Figure 3

pdf(paste0("Figure_3_NEW2.pdf"), width=11.0/3, height=9/3) # dev.new(width=11.0/3, height=9/3)
par(oma=c(0,0,0,0), mar=c(0,0,0,0), lwd=0.4, col="gray30", col.axis="gray30", fg="gray30")
plot(regions_lam08, col="gray95", border="gray50", lwd=0.8)
dev.off()

# 10. Mapping the VOC IBD patterns using MAPI, with the patristic distance as distance metric

	# 10.1. MAPI analyses based on the full trees

for (h in 1:length(variants))
	{
		tab1 = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.csv"), head=T)
		tab2 = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/PostCodes.csv"), head=T)[,c("node1","node2","patristic")]
		nodes_pairs = as.matrix(tab2[,c("node1","node2")]); metric = cbind(nodes_pairs, tab2[,"patristic"]); colnames(metric) = c("ind1","ind2","value")
		nodes = unique(c(nodes_pairs[,1],nodes_pairs[,2])); samples = matrix(nrow=length(nodes), ncol=3); colnames(samples) = c("ind","x","y")
		for (i in 1:length(nodes))
			{
				samples[i,"ind"] = nodes[i]; index = which(tab1[,"node2"]==nodes[i])
				samples[i,"x"] = tab1[index,"endLon"]; samples[i,"y"] = tab1[index,"endLat"]
			}
		spatial_points_sf1 = st_as_sf(data.frame(samples[,c("x","y")]), coords=c("x","y"), crs=wgs84)
		spatial_points_sf2 = st_transform(spatial_points_sf1, crs(postCodes_lam08))
		pts2 = as(spatial_points_sf2, "Spatial")@coords; samples[,c("x","y")] = pts2[,1:2]
		clean_list = MAPI_CheckData(samples, metric)
		samples_checked = clean_list[["samples"]]; metric_checked = clean_list[["metric"]]
		hw = MAPI_EstimateHalfwidth(samples_checked, crs=3812, beta=0.25) # ~446m, too small...?
		grid = MAPI_GridHexagonal(samples_checked, crs=3812, hw=2500)
		my_results = MAPI_RunOnGrid(samples_checked, metric_checked, grid=grid, nbPermuts=1000, nbCores=5)
		saveRDS(my_results, paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.rds"))
	}
for (h in 1:length(variants))
	{
		my_results = readRDS(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.rds"))
		my_tails = MAPI_Tails(my_results, alpha=0.05) # MAPI_Plot2(my_results, tails=my_tails)
		st_write(my_results, paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.shp"))
		st_write(my_tails, paste0("All_BEAST_RRW_analyses/",variants[h],"/MAPI_tails.shp"))
	}
pol = shapefile("Administrative_shapefiles/Belgium_borders_proj.shp")@polygons[[1]]@Polygons[[1]]
# colourScale = colorRampPalette(brewer.pal(9,"YlOrBr"))(121)[11:111]
colourScale = rev(colorRampPalette(brewer.pal(9,"RdYlBu"))(121)[11:111])
my_results_list = list(); my_tails_list = list(); minV = 9999; maxV = -9999
for (h in 1:length(variants))
	{
		my_results = shapefile(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.shp"))
		my_tails = shapefile(paste0("All_BEAST_RRW_analyses/",variants[h],"/MAPI_tails.shp"))
		centroids1 = coordinates(my_results)
		my_results@data$included = point.in.polygon(centroids1[,1], centroids1[,2], pol@coords[,1], pol@coords[,2])
		my_results_list[[h]] = subset(my_results, included==1)
		my_tails_list[[h]] = intersect(my_tails, my_results_list[[h]])
	}
for (h in 1:length(variants))
	{
		if (minV > min(my_results_list[[h]]@data[,"avg_value"], na.rm=T)) minV = min(my_results_list[[h]]@data[,"avg_value"], na.rm=T)
		if (maxV < max(my_results_list[[h]]@data[,"avg_value"], na.rm=T)) maxV = max(my_results_list[[h]]@data[,"avg_value"], na.rm=T)
	}
pdf(paste0("Figure_4_NEW.pdf"), width=11, height=9/3) # dev.new(width=11, height=9)
par(mfrow=c(1,3), oma=c(0,0,0,0), mar=c(0,0,0,0), lwd=0.4, col="gray30", col.axis="gray30", fg="gray30")
for (h in 1:length(variants))
	{
		plot(my_results_list[[h]], col=NA, border="gray30", lwd=1.2)
		cols = colourScale[(((my_results_list[[h]]@data[,"avg_value"]-minV)/(maxV-minV))*100)+1]
		plot(my_results_list[[h]], add=T, col=cols, border="gray30", lwd=0.2)
		lower_tails = subset(my_tails_list[[h]], tail=="lower")
		upper_tails = subset(my_tails_list[[h]], tail=="upper")
		plot(lower_tails, add=T, col="#4D4D4D33", border="#4D4D4D", lwd=0.4)
		plot(upper_tails, add=T, col=NA, border="#4D4D4D", lwd=1)
		rast = raster(matrix(nrow=1, ncol=2)); rast[1] = minV; rast[2] = maxV
		if (h == 1) mtext(expression(bold("A")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
		if (h == 2) mtext(expression(bold("B")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
		if (h == 3) mtext(expression(bold("C")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
		mtext(variant_names[h], side=3, at=523000, line=-18.1, cex=1, col="gray30", adj=0)
		mtext("MAPI (on patristic distances)", side=3, at=523000, line=-19.8, cex=0.8, col="gray30", adj=0)
		plot(rast, legend.only=T, add=T, col=colourScale, legend.width=0.5, legend.shrink=0.3, smallplot=c(0.04,0.52,0.08,0.10),
			 legend.args=list(text="", cex=0.8, line=0.3, col="gray30"), horizontal=T,
		 	 axis.args=list(cex.axis=1, lwd=0, lwd.tick=0.4, tck=-0.9, col.axis="gray30", line=0, mgp=c(0,0.5,0), at=seq(0.1,0.7,0.2)))
	}
dev.off()

	# 10.2. MAPI analyses based on subsampled trees

nberOfReplicates = 3; analysis_IDs = c(); set.seed(0) # seed only set here, to get reproducible subsampling replicates
for (h in 1:length(variants))
	{
		analysis_IDs = c(analysis_IDs, paste0(variants[h],"_full"))
		if (variants[h] != "O-BA1") analysis_IDs = c(analysis_IDs, paste0(variants[h],"_sub",1:nberOfReplicates))
	}
mapi_statistics = matrix(nrow=length(analysis_IDs), ncol=7); row.names(mapi_statistics) = analysis_IDs
colnames(mapi_statistics) = c("clades","tipNodes","nodePairs","lowerCells","upperCells","lowerArea","upperArea")
tip_nodes_list = list(); tip_counts_list = list(); samples_list = list(); metrics_list = list()
for (h in 1:length(variants))
	{
		tab1 = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades.csv"), head=T)
		tab2 = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/PostCodes.csv"), head=T)[,c("node1","node2","patristic")]
		tips = tab1[which(!tab1[,"node2"]%in%tab1[,"node1"]),] # tip nodes, i.e. nodes that are not the ancestor of another node
		samples = matrix(nrow=dim(tips)[1], ncol=3); colnames(samples) = c("ind","x","y")
		samples[,"ind"] = tips[,"node2"]; samples[,"x"] = tips[,"endLon"]; samples[,"y"] = tips[,"endLat"]
		spatial_points_sf1 = st_as_sf(data.frame(samples[,c("x","y")]), coords=c("x","y"), crs=wgs84)
		spatial_points_sf2 = st_transform(spatial_points_sf1, crs(postCodes_lam08))
		pts2 = as(spatial_points_sf2, "Spatial")@coords; samples[,c("x","y")] = pts2[,1:2]
		clade_IDs = unique(tips[,"cladeID"]); clade_IDs = clade_IDs[order(clade_IDs)]
		tip_counts = matrix(nrow=length(clade_IDs), ncol=1); colnames(tip_counts) = "size"; row.names(tip_counts) = clade_IDs
		for (i in 1:length(clade_IDs)) tip_counts[i,"size"] = sum(tips[,"cladeID"]==clade_IDs[i])
		metric = cbind(as.matrix(tab2[,c("node1","node2")]), tab2[,"patristic"]); colnames(metric) = c("ind1","ind2","value")
		tip_nodes_list[[h]] = tips[,c("cladeID","node2")]; tip_counts_list[[h]] = tip_counts
		samples_list[[h]] = samples; metrics_list[[h]] = metric
		mapi_statistics[paste0(variants[h],"_full"),"clades"] = length(clade_IDs)
		mapi_statistics[paste0(variants[h],"_full"),"tipNodes"] = dim(tips)[1]
		mapi_statistics[paste0(variants[h],"_full"),"nodePairs"] = dim(metric)[1]
	}
reference_sizes = tip_counts_list[[which(variants=="O-BA1")]][,"size"] # 259 clade sizes, median = 4 and maximum = 215 tip nodes
for (h in 1:length(variants))
	{
		if (variants[h] != "O-BA1")
			{
				tips = tip_nodes_list[[h]]; tip_counts = tip_counts_list[[h]]
				samples = samples_list[[h]]; metric = metrics_list[[h]]
				clean_list = MAPI_CheckData(samples, metric) # grid built on all the tip nodes of the VOC, so that
				grid = MAPI_GridHexagonal(clean_list[["samples"]], crs=3812, hw=2500) # it is the grid of subsection 10.1
				for (r in 1:nberOfReplicates)
					{
						clade_IDs = row.names(tip_counts)
						if (length(clade_IDs) > length(reference_sizes)) clade_IDs = sample(clade_IDs, length(reference_sizes))
						sizes = tip_counts[clade_IDs,"size"]; targets = sort(sample(reference_sizes, length(clade_IDs)))
						targets = targets[rank(sizes, ties.method="first")] # target sizes matched by rank to the focal clade sizes
						indices = which(targets > sizes); targets[indices] = sizes[indices] # a clade cannot be subsampled to more tip nodes than it has
						retained_nodes = c()
						for (i in 1:length(clade_IDs))
							{
								nodes = tips[which(tips[,"cladeID"]==clade_IDs[i]),"node2"]
								retained_nodes = c(retained_nodes, sample(nodes, targets[i]))
							}
						samples_sub = samples[which(samples[,"ind"]%in%retained_nodes),]
						metric_sub = metric[which((metric[,"ind1"]%in%retained_nodes)&(metric[,"ind2"]%in%retained_nodes)),]
						clean_list = MAPI_CheckData(samples_sub, metric_sub)
						samples_checked = clean_list[["samples"]]; metric_checked = clean_list[["metric"]]
						my_results = MAPI_RunOnGrid(samples_checked, metric_checked, grid=grid, nbPermuts=1000, nbCores=5)
						saveRDS(my_results, paste0("All_BEAST_RRW_analyses/",variants[h],"/Subsamples",r,".rds"))
						mapi_statistics[paste0(variants[h],"_sub",r),"clades"] = length(clade_IDs)
						mapi_statistics[paste0(variants[h],"_sub",r),"tipNodes"] = sum(targets)
						mapi_statistics[paste0(variants[h],"_sub",r),"nodePairs"] = dim(metric_sub)[1]
					}
			}
	}
pol = shapefile("Administrative_shapefiles/Belgium_borders_proj.shp")@polygons[[1]]@Polygons[[1]]
colourScale = rev(colorRampPalette(brewer.pal(9,"RdYlBu"))(121)[11:111])
my_results_list = list(); my_tails_list = list(); minV = 9999; maxV = -9999
for (h in 1:length(analysis_IDs))
	{
		texts = unlist(strsplit(analysis_IDs[h],"_"))
		if (texts[2] == "full")
			{
				my_results = readRDS(paste0("All_BEAST_RRW_analyses/",texts[1],"/All_clades.rds"))
			}	else	{
				my_results = readRDS(paste0("All_BEAST_RRW_analyses/",texts[1],"/Subsamples",gsub("sub","",texts[2]),".rds"))
			}
		my_tails = MAPI_Tails(my_results, alpha=0.05); tab = st_drop_geometry(my_results)
		included = point.in.polygon(tab[,"x"], tab[,"y"], pol@coords[,1], pol@coords[,2])
		my_results = my_results[which(included == 1),]; tab = st_drop_geometry(my_results) # only keeping the cells
		indices1 = which(tab[,"ltP"] <= 0.05); indices2 = which(tab[,"utP"] <= 0.05) # whose centre is in Belgium
		mapi_statistics[analysis_IDs[h],"lowerCells"] = length(indices1)
		mapi_statistics[analysis_IDs[h],"upperCells"] = length(indices2)
		mapi_statistics[analysis_IDs[h],"lowerArea"] = sum(as.numeric(st_area(my_results[indices1,])))/10^6 # in km2
		mapi_statistics[analysis_IDs[h],"upperArea"] = sum(as.numeric(st_area(my_results[indices2,])))/10^6
		my_results_list[[h]] = my_results; my_tails_list[[h]] = suppressWarnings(st_intersection(my_tails, st_union(st_geometry(my_results))))
		if (texts[2] != "full") # the colour scale is shared by all the panels of the figure reporting the subsampled analyses
			{
				if (minV > min(tab[,"avg_value"], na.rm=T)) minV = min(tab[,"avg_value"], na.rm=T)
				if (maxV < max(tab[,"avg_value"], na.rm=T)) maxV = max(tab[,"avg_value"], na.rm=T)
			}
		print(round(mapi_statistics[analysis_IDs[h],],1))
	}
write.csv(round(mapi_statistics,1), "MAPI_subsamplings.csv", quote=F)
pdf(paste0("Figure_S2_NEW.pdf"), width=11, height=9) # dev.new(width=11, height=9)
par(mfrow=c(3,3), oma=c(0,0,0,0), mar=c(0,0,0,0), lwd=0.4, col="gray30", col.axis="gray30", fg="gray30")
variant_names_temp = c(rep("Alpha",4),rep("Delta",4),"Omicron (BA.1)")
for (g in c(2,6,9,3,7,9,4,8,9))
	{
		my_results = my_results_list[[g]]; my_tails = my_tails_list[[g]]
		tab = st_drop_geometry(my_results); cols = colourScale[(((tab[,"avg_value"]-minV)/(maxV-minV))*100)+1]				
		plot(st_geometry(my_results), col=NA, border="gray30", lwd=1.2)
		plot(st_geometry(my_results), add=T, col=cols, border="gray30", lwd=0.2)
		lower_tails = my_tails[which(st_drop_geometry(my_tails)[,"tail"]=="lower"),]
		upper_tails = my_tails[which(st_drop_geometry(my_tails)[,"tail"]=="upper"),]
		plot(st_geometry(lower_tails), add=T, col="#4D4D4D33", border="#4D4D4D", lwd=0.4)
		plot(st_geometry(upper_tails), add=T, col=NA, border="#4D4D4D", lwd=1)
		rast = raster(matrix(nrow=1, ncol=2)); rast[1] = minV; rast[2] = maxV
		mtext(variant_names_temp[g], side=3, at=523000, line=-18.1, cex=1, col="gray30", adj=0)
		if (g == 2) mtext(expression(bold("A")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
		if (g == 3) mtext(expression(bold("B")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
		if (g == 4) mtext(expression(bold("C")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
		mtext(paste0("MAPI (patristic distances)"), side=3, at=523000, line=-19.8, cex=0.8, col="gray30", adj=0)
		plot(rast, legend.only=T, add=T, col=colourScale, legend.width=0.5, legend.shrink=0.3, smallplot=c(0.04,0.52,0.08,0.10),
			 legend.args=list(text="", cex=0.8, line=0.3, col="gray30"), horizontal=T,
			 axis.args=list(cex.axis=1, lwd=0, lwd.tick=0.4, tck=-0.9, col.axis="gray30", line=0, mgp=c(0,0.5,0), at=seq(0.1,0.7,0.2)))
	}
dev.off()

# 11. Generating some null dispersal models through a phylogenetic branch randomisation approach

worldPop_raster = raster("2020_worldPop_rast.tif")
empty_raster = worldPop_raster; empty_raster[!is.na(empty_raster[])] = 0
country_wgs84 = shapefile("Administrative_shapefiles/Belgium_GADM_admin0.shp")
empty_raster_country = mask(crop(empty_raster, country_wgs84), country_wgs84)
worldPop_raster_country = mask(crop(worldPop_raster, country_wgs84), country_wgs84)
for (h in 1:length(variants))
	{
		localTreesDirectory = paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext")
		randomisationDirectory = paste0(localTreesDirectory,"/Classic_randomisations"); envVariable = empty_raster_country; randomProcedure = 3; repulsion = NULL; overwrite = TRUE
		treesRandomisation(localTreesDirectory, randomisationDirectory, nberOfExtractionFiles, envVariable, randomProcedure, repulsion, overwrite)
	}
for (h in 1:length(variants))
	{
		for (i in 1:nberOfExtractionFiles)
			{
				tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/Classic_randomisations/TreeRandomisation_",i,".csv"), head=T)
				tab$startRegion = as.character(sp::over(SpatialPoints(tab[,c("startLon","startLat")], crs(regions_wgs84)), regions_wgs84)[,"NAME_1"])
				tab$endRegion = as.character(sp::over(SpatialPoints(tab[,c("endLon","endLat")], crs(regions_wgs84)), regions_wgs84)[,"NAME_1"])
				tab$startProvince = as.character(sp::over(SpatialPoints(tab[,c("startLon","startLat")], crs(provinces_wgs84)), provinces_wgs84)[,"HASC_2"])
				tab$endProvince = as.character(sp::over(SpatialPoints(tab[,c("endLon","endLat")], crs(provinces_wgs84)), provinces_wgs84)[,"HASC_2"])
				tab$startPostCode = as.character(sp::over(SpatialPoints(tab[,c("startLon","startLat")], crs(postCodes_wgs84)), postCodes_wgs84)[,"nouveau_PO"])
				tab$endPostCode = as.character(sp::over(SpatialPoints(tab[,c("endLon","endLat")], crs(postCodes_wgs84)), postCodes_wgs84)[,"nouveau_PO"])
				write.csv(tab, paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/Classic_randomisations/TreeRandomisation_",i,".csv"), row.names=F, quote=F)
			}
	}
for (h in 1:length(variants))
	{
		localTreesDirectory = paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext")
		randomisationDirectory = localTreesDirectory; envVariable = worldPop_raster_country; randomProcedure = 3; repulsion = FALSE; overwrite = TRUE
		treesRandomisation(localTreesDirectory, randomisationDirectory, nberOfExtractionFiles, envVariable, randomProcedure, repulsion, overwrite)
	}
for (h in 1:length(variants))
	{
		for (i in 1:nberOfExtractionFiles)
			{
				tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeRandomisation_",i,".csv"), head=T)
				tab$startRegion = as.character(sp::over(SpatialPoints(tab[,c("startLon","startLat")], crs(regions_wgs84)), regions_wgs84)[,"NAME_1"])
				tab$endRegion = as.character(sp::over(SpatialPoints(tab[,c("endLon","endLat")], crs(regions_wgs84)), regions_wgs84)[,"NAME_1"])
				tab$startProvince = as.character(sp::over(SpatialPoints(tab[,c("startLon","startLat")], crs(provinces_wgs84)), provinces_wgs84)[,"HASC_2"])
				tab$endProvince = as.character(sp::over(SpatialPoints(tab[,c("endLon","endLat")], crs(provinces_wgs84)), provinces_wgs84)[,"HASC_2"])
				tab$startPostCode = as.character(sp::over(SpatialPoints(tab[,c("startLon","startLat")], crs(postCodes_wgs84)), postCodes_wgs84)[,"nouveau_PO"])
				tab$endPostCode = as.character(sp::over(SpatialPoints(tab[,c("endLon","endLat")], crs(postCodes_wgs84)), postCodes_wgs84)[,"nouveau_PO"])
				write.csv(tab, paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeRandomisation_",i,".csv"), row.names=F, quote=F)
			}
	}

lambert_2008 = TRUE; plottingHPDregions = FALSE # using WGS84 coordinates if plotting HPD regions
cut_offs = list(); cut_off_names = list(); tabs = list(); polygons_list = list()
cut_offs[[1]] = decimal_date(ymd("2020-01-01","2021-03-01","2021-05-01","2021-08-01"))
cut_offs[[2]] = decimal_date(ymd("2020-01-01","2021-08-01","2021-11-01","2022-02-01"))
cut_offs[[3]] = decimal_date(ymd("2021-11-01","2022-01-01","2022-02-01","2022-05-01"))
cut_off_names[[1]] = c(NA,c("28/12/2020 - 28/02/2021","01/03/2021 - 30/04/2021","01/05/2021 - 31/07/2021"))
cut_off_names[[2]] = c(NA,c("05/04/2021 - 31/07/2021","01/08/2021 - 31/10/2021","01/11/2021 - 31/12/2021"))
cut_off_names[[3]] = c(NA,c("01/11/2021 - 31/12/2021","01/01/2022 - 31/01/2022","01/02/2022 - 30/04/2022"))
minYears = rep(NA, length(variants)); maxYears = rep(NA, length(variants))
for (h in 1:length(variants))
	{
		tabs[[h]] = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeRandomisation_1.csv"), head=T)
		minYears[h] = min(tabs[[h]][,"startYear"]); maxYears[h] = max(tabs[[h]][,"endYear"])
	}
colourScale = rev(colorRampPalette(brewer.pal(11,"PuOr"))(141)[26:126]); cexNode = 0.7

pdf(paste0("3_randomlisations.pdf"), width=11, height=9) # dev.new(width=11, height=9)
par(mfrow=c(3,3), oma=c(0,0,0,0), mar=c(0,0,0,0), lwd=0.4, col="gray30", col.axis="gray30", fg="gray30")
for (g in 1:length(variants))
	{
		tab = tabs[[g]]; selectedBranches = 1:dim(tab)[1]
		if (lambert_2008)
			{
				spatial_points_sf1 = st_as_sf(tab[,c("startLon","startLat")], coords=c("startLon","startLat"), crs=wgs84)
				spatial_points_sf2 = st_transform(spatial_points_sf1, crs(postCodes_lam08))
				pts2 = as(spatial_points_sf2, "Spatial")@coords; tab[,c("startLon","startLat")] = pts2[,1:2]
				spatial_points_sf1 = st_as_sf(tab[,c("endLon","endLat")], coords=c("endLon","endLat"), crs=wgs84)
				spatial_points_sf2 = st_transform(spatial_points_sf1, crs(postCodes_lam08))
				pts2 = as(spatial_points_sf2, "Spatial")@coords; tab[,c("endLon","endLat")] = pts2[,1:2]
			}
		startYears_indices = (((tab[,"startYear"]-minYears[g])/(maxYears[g]-minYears[g]))*100)+1
		endYears_indices = (((tab[,"endYear"]-minYears[g])/(maxYears[g]-minYears[g]))*100)+1
		startYears_colours = colourScale[startYears_indices]; endYears_colours = colourScale[endYears_indices]
		if (plottingHPDregions)
			{
				polygons = polygons_list[[g]]; polygons_colours = rep(NA, length(polygons_list[[g]]))
				for (i in 1:length(polygons))
					{
						date = as.numeric(names(polygons[[i]]))
						polygon_index = round((((date-minYears[g])/(maxYears[g]-minYears[g]))*100)+1)
						polygons_colours[i] = paste0(colourScale[polygon_index],"40")
					}
			}
		for (h in 2:length(cut_offs[[g]]))
			{
				if (lambert_2008 == TRUE) plot(provinces_lam08, col="gray90", border=NA, lwd=0.01)
				if (lambert_2008 == FALSE) plot(provinces_wgs84, col="gray90", border=NA, lwd=0.01)
				if (plottingHPDregions)
					{
						for (i in length(polygons):1)
							{
								pol_year = as.numeric(names(polygons[[i]]))
								if ((length(polygons[[i]]@polygons) > 0)&(pol_year >= cut_offs[[g]][h-1])&(pol_year < cut_offs[[g]][h]))
									{
										pol = polygons[[i]]; # pol = crop(pol, provinces_wgs84)
										plot(pol, axes=F, col=polygons_colours[i], add=T, border=NA)
									}
							}
					}
				if (lambert_2008 == FALSE)
					{
						plot(provinces_wgs84, col=NA, border="gray50", lwd=0.2, add=T)
						plot(provinces_wgs84, col=NA, border="gray50", lwd=0.6, add=T)
					}
				if (lambert_2008 == TRUE)
					{
						plot(provinces_lam08, col=NA, border="gray50", lwd=0.2, add=T)
						plot(provinces_lam08, col=NA, border="gray50", lwd=0.6, add=T)
					}
				for (i in selectedBranches)
					{
						if ((tab[i,"endYear"] >= cut_offs[[g]][h-1])&(tab[i,"endYear"] < cut_offs[[g]][h]))
							{
								curvedarrow(cbind(tab[i,"startLon"],tab[i,"startLat"]), cbind(tab[i,"endLon"],tab[i,"endLat"]), arr.length=0,
										    arr.width=0, lwd=0.2, lty=1, lcol="gray30", arr.col=NA, arr.pos=F, curve=0.1, dr=NA, endhead=F)
							}
					}
				for (i in rev(selectedBranches))
					{
						if ((!tab[i,"node1"]%in%tab[selectedBranches,"node2"])&(tab[i,"startYear"] >= cut_offs[[g]][h-1])&(tab[i,"startYear"] < cut_offs[[g]][h]))
							{
								points(tab[i,"startLon"], tab[i,"startLat"], pch=16, col=startYears_colours[i], cex=cexNode)
								points(tab[i,"startLon"], tab[i,"startLat"], pch=1, col="gray30", cex=cexNode, lwd=0.2)
							}
						if ((tab[i,"endYear"] >= cut_offs[[g]][h-1])&(tab[i,"endYear"] < cut_offs[[g]][h]))
							{
								points(tab[i,"endLon"], tab[i,"endLat"], pch=16, col=endYears_colours[i], cex=cexNode)
								points(tab[i,"endLon"], tab[i,"endLat"], pch=1, col="gray30", cex=cexNode, lwd=0.2)
							}
					}
				rast = raster(matrix(nrow=1, ncol=2)); rast[1] = minYears[[g]]; rast[2] = maxYears[[g]]
				if ((lambert_2008)&(g == 1)&(h == 2)) mtext(expression(bold("A")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
				if ((lambert_2008)&(g == 2)&(h == 2)) mtext(expression(bold("B")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
				if ((lambert_2008)&(g == 3)&(h == 2)) mtext(expression(bold("C")), side=3, at=523000, line=-2.5, cex=1, col="gray30", adj=0)
				if (variants[g] != "O-BA1")
					{
						selectedDates = c("2021-04-01","2021-07-01","2021-11-01","2022-03-01","2022-05-01")
						selectedLabels = c("01/04/2021","01/07/2021","01/11/2021","01/03/2022","01/05/2022")
					}	else	{
						selectedDates = c("2021-04-01","2021-07-01","2022-01-01","2022-03-01","2022-05-01")
						selectedLabels = c("01/04/2021","01/07/2021","01/01/2022","01/03/2022","01/05/2022")
					}
				ats = decimal_date(ymd(selectedDates)); labels = selectedLabels
				plot(rast, legend.only=T, add=T, col=colourScale, legend.width=0.5, legend.shrink=0.3, smallplot=c(0.04,0.52,0.08,0.10),
					 legend.args=list(text="", cex=0.8, line=0.3, col="gray30"), horizontal=T,
					 axis.args=list(cex.axis=1, lwd=0, lwd.tick=0.4, tck=-0.9, col.axis="gray30", line=0, mgp=c(0,0.5,0), at=ats, label=labels))
				if (lambert_2008 == TRUE)
					{
						mtext(variant_names[g], side=3, at=523000, line=-18.1, cex=1, col="gray30", adj=0)
						mtext(cut_off_names[[g]][h], side=3, at=523000, line=-19.8, cex=0.8, col="gray30", adj=0)
					}	else	{
						text = unlist(strsplit(cut_off_names[[g]][h]," "))
						mtext(text[1], side=3, at=3.37, line=-16.6, cex=0.8, col="gray30")
						mtext(text[2], side=3, at=3.37, line=-17.3, cex=0.8, col="gray30")
						mtext(text[3], side=3, at=3.37, line=-18.2, cex=0.8, col="gray30")	
					}
		    }
	}
dev.off()

# 12. Evaluating the association between viral lineage dispersal location and population density

worldPop_raster = raster("2020_worldPop_rast.tif")
post_code_population = matrix(nrow=dim(postCodes_wgs84@data)[1], ncol=2)
row.names(post_code_population) = postCodes_wgs84@data[,"nouveau_PO"]
colnames(post_code_population) = c("population_count","population_density_per_km2")
post_code_population[,1] = exactextractr::exact_extract(worldPop_raster, postCodes_wgs84, "sum", progress=F)
post_code_population[,2] = (post_code_population[,1]/(postCodes_wgs84@data[,"F_AREA"]/10^6))
E_obs_list = list(); E_ran_list = list(); R_obs_list = list(); R_ran_list = list()
for (h in 1:length(variants))
	{
		E_obs = rep(NA, nberOfExtractionFiles); E_ran = rep(NA, nberOfExtractionFiles)
		R_obs = rep(NA, nberOfExtractionFiles); R_ran = rep(NA, nberOfExtractionFiles)
		for (i in 1:nberOfExtractionFiles)
			{
				ran = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/Classic_randomisations/TreeRandomisation_",i,".csv"), head=T)
				nodes1_nodes2_ran = paste0(ran[,"node1"],"_",ran[,"node2"])
				pop_density_values = matrix(nrow=dim(ran)[1], ncol=2)
				for (j in 1:dim(pop_density_values)[1])
					{
						index1 = which(row.names(post_code_population)==ran[j,"startPostCode"])
						index2 = which(row.names(post_code_population)==ran[j,"endPostCode"])
						if (length(index1) == 1) pop_density_values[j,1] = post_code_population[index1,"population_density_per_km2"]
						if (length(index2) == 1) pop_density_values[j,2] = post_code_population[index2,"population_density_per_km2"]
					}
				E_ran[i] = mean(pop_density_values[,2], na.rm=T); R_ran[i] = mean(pop_density_values[,2]-pop_density_values[,1], na.rm=T)
				obs = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeExtractions_",i,".csv"), head=T)
				nodes1_nodes2_obs = paste0(obs[,"node1"],"_",obs[,"node2"]); obs = obs[which(nodes1_nodes2_obs%in%nodes1_nodes2_ran),]
				pop_density_values = matrix(nrow=dim(obs)[1], ncol=2)
				for (j in 1:dim(pop_density_values)[1])
					{
						index1 = which(row.names(post_code_population)==obs[j,"startPostCode"])
						index2 = which(row.names(post_code_population)==obs[j,"endPostCode"])
						if (length(index1) == 1) pop_density_values[j,1] = post_code_population[index1,"population_density_per_km2"]
						if (length(index2) == 1) pop_density_values[j,2] = post_code_population[index2,"population_density_per_km2"]
					}
				E_obs[i] = mean(pop_density_values[,2], na.rm=T); R_obs[i] = mean(pop_density_values[,2]-pop_density_values[,1], na.rm=T)
			}
		E_obs_list[[h]] = E_obs; E_ran_list[[h]] = E_ran; R_obs_list[[h]] = R_obs; R_ran_list[[h]] = R_ran
	}
for (h in 1:length(variants))
	{
		p_E = sum(E_obs_list[[h]] > E_ran_list[[h]])/length(E_obs_list[[h]]); BF_E = (p_E/(1-p_E))/(0.5/(1-0.5)); print(BF_E)
		p_R = sum(R_obs_list[[h]] > R_ran_list[[h]])/length(R_obs_list[[h]]); BF_R = (p_R/(1-p_R))/(0.5/(1-0.5)); print(BF_R)
	}	# all BF are >99, which is expected given the subsampling by number of cases (the number of cases being correlated with population density)

# 13. Investigating the impact of administrative borders on the dispersal frequency of lineages

fwdf_obs_list = list(); fwdf_ran_list = list() # "fwdf" = frequency of lineage dispersal events starting from Flanders or Wallonia and transiting between the two regions
lbdf_obs_list = list(); lbdf_ran_list = list() # "lbdf" = frequency of lineage dispersal events starting from Brusseks and leaving it
abdf_obs_list = list(); abdf_ran_list = list() # "lbdf" = frequency of lineage dispersal events starting from outside Brussels and enterring it
crdf_obs_list = list(); crdf_ran_list = list() # "crdf" = frequency of lineage dispersal events transiting between two different regions
cpdf_obs_list = list(); cpdf_ran_list = list() # "cpdf" = frequency of lineage dispersal events transiting between two different provinces
provinces_in_Flanders = c("BE.LI","BE.OV","BE.WV","BE.AN","BE.VB")
provinces_in_Wallonia = c("BE.LG","BE.LX","BE.HT","BE.NA","BE.BW")
regionAssignment = function(provinces)
	{
		regions = rep(NA, length(provinces))
		regions[which(provinces%in%provinces_in_Flanders)] = "Flanders"
		regions[which(provinces%in%provinces_in_Wallonia)] = "Wallonia"
		regions[which(provinces=="BE.BU")] = "Brussels"
		return(regions)
	}
for (h in 1:length(variants))
	{
		fwdf_obs = rep(NA, nberOfExtractionFiles); fwdf_ran = rep(NA, nberOfExtractionFiles)
		lbdf_obs = rep(NA, nberOfExtractionFiles); lbdf_ran = rep(NA, nberOfExtractionFiles)
		abdf_obs = rep(NA, nberOfExtractionFiles); abdf_ran = rep(NA, nberOfExtractionFiles)
		crdf_obs = rep(NA, nberOfExtractionFiles); crdf_ran = rep(NA, nberOfExtractionFiles)
		cpdf_obs = rep(NA, nberOfExtractionFiles); cpdf_ran = rep(NA, nberOfExtractionFiles)
		for (i in 1:nberOfExtractionFiles)
			{
				ran = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeRandomisation_",i,".csv"), head=T)
				nodes1_nodes2_ran = paste0(ran[,"node1"],"_",ran[,"node2"])
				ran = ran[which((!is.na(ran[,"startProvince"]))&(!is.na(ran[,"endProvince"]))),]
				denominator = sum((ran[,"startProvince"]%in%c(provinces_in_Flanders,provinces_in_Wallonia))&(ran[,"endProvince"]%in%c(provinces_in_Flanders,provinces_in_Wallonia)))
				fwdf_ran[i] = (sum((ran[,"startProvince"]%in%provinces_in_Flanders)&(ran[,"endProvince"]%in%provinces_in_Wallonia))+
							   sum((ran[,"endProvince"]%in%provinces_in_Flanders)&(ran[,"startProvince"]%in%provinces_in_Wallonia)))/denominator
				lbdf_ran[i] = (sum((ran[,"startProvince"]=="BE.BU")&(ran[,"endProvince"]!="BE.BU")))/sum(ran[,"startProvince"]=="BE.BU")
				abdf_ran[i] = (sum((ran[,"startProvince"]!="BE.BU")&(ran[,"endProvince"]=="BE.BU")))/sum(ran[,"endProvince"]=="BE.BU")
				startRegions = regionAssignment(ran[,"startProvince"]); endRegions = regionAssignment(ran[,"endProvince"])
				indices = which((!is.na(startRegions))&(!is.na(endRegions)))
				crdf_ran[i] = sum(startRegions[indices]!=endRegions[indices])/length(indices)
				cpdf_ran[i] = sum(ran[,"startProvince"]!=ran[,"endProvince"])/dim(ran)[1]
				obs = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeExtractions_",i,".csv"), head=T)
				nodes1_nodes2_obs = paste0(obs[,"node1"],"_",obs[,"node2"]); obs = obs[which(nodes1_nodes2_obs%in%nodes1_nodes2_ran),]
				obs = obs[which((!is.na(obs[,"startProvince"]))&(!is.na(obs[,"endProvince"]))),]
				denominator = sum((obs[,"startProvince"]%in%c(provinces_in_Flanders,provinces_in_Wallonia))&(obs[,"endProvince"]%in%c(provinces_in_Flanders,provinces_in_Wallonia)))
				fwdf_obs[i] = (sum((obs[,"startProvince"]%in%provinces_in_Flanders)&(obs[,"endProvince"]%in%provinces_in_Wallonia))+
							   sum((obs[,"endProvince"]%in%provinces_in_Flanders)&(obs[,"startProvince"]%in%provinces_in_Wallonia)))/denominator
				lbdf_obs[i] = (sum((obs[,"startProvince"]=="BE.BU")&(obs[,"endProvince"]!="BE.BU")))/sum(obs[,"startProvince"]=="BE.BU")
				abdf_obs[i] = (sum((obs[,"startProvince"]!="BE.BU")&(obs[,"endProvince"]=="BE.BU")))/sum(obs[,"endProvince"]=="BE.BU")
				startRegions = regionAssignment(obs[,"startProvince"]); endRegions = regionAssignment(obs[,"endProvince"])
				indices = which((!is.na(startRegions))&(!is.na(endRegions)))
				crdf_obs[i] = sum(startRegions[indices]!=endRegions[indices])/length(indices)
				cpdf_obs[i] = sum(obs[,"startProvince"]!=obs[,"endProvince"])/dim(obs)[1]
			}
		fwdf_obs_list[[h]] = fwdf_obs; fwdf_ran_list[[h]] = fwdf_ran
		lbdf_obs_list[[h]] = lbdf_obs; lbdf_ran_list[[h]] = lbdf_ran; abdf_obs_list[[h]] = abdf_obs; abdf_ran_list[[h]] = abdf_ran
		crdf_obs_list[[h]] = crdf_obs; crdf_ran_list[[h]] = crdf_ran; cpdf_obs_list[[h]] = cpdf_obs; cpdf_ran_list[[h]] = cpdf_ran
	}
for (h in 1:length(variants))
	{
		p = sum(fwdf_obs_list[[h]] > fwdf_ran_list[[h]])/length(fwdf_obs_list[[h]]); BF = (p/(1-p))/(0.5/(1-0.5)); print(round(BF,1)) #  0.0 (Alpha), 0.0 (Delta),  0.1 (O-BA1)
		p = sum(fwdf_obs_list[[h]] < fwdf_ran_list[[h]])/length(fwdf_obs_list[[h]]); BF = (p/(1-p))/(0.5/(1-0.5)); print(round(BF,1)) #  >99 (Alpha), >99 (Delta), 19.0 (O-BA1)
		p = sum(lbdf_obs_list[[h]] > lbdf_ran_list[[h]])/length(lbdf_obs_list[[h]]); BF = (p/(1-p))/(0.5/(1-0.5)); print(round(BF,1)) #  0.0 (Alpha), 0.0 (Delta),  0.1 (O-BA1)
		p = sum(lbdf_obs_list[[h]] < lbdf_ran_list[[h]])/length(lbdf_obs_list[[h]]); BF = (p/(1-p))/(0.5/(1-0.5)); print(round(BF,1)) # 24.0 (Alpha), >99 (Delta), 15.7 (O-BA1)
		p = sum(abdf_obs_list[[h]] > abdf_ran_list[[h]])/length(abdf_obs_list[[h]]); BF = (p/(1-p))/(0.5/(1-0.5)); print(round(BF,1)) #  4.0 (Alpha), 2.7 (Delta),  0.9 (O-BA1)
		p = sum(abdf_obs_list[[h]] < abdf_ran_list[[h]])/length(abdf_obs_list[[h]]); BF = (p/(1-p))/(0.5/(1-0.5)); print(round(BF,1)) #  0.2 (Alpha), 0.4 (Delta),  1.2 (O-BA1)
		p = sum(crdf_obs_list[[h]] > crdf_ran_list[[h]])/length(crdf_obs_list[[h]]); BF = (p/(1-p))/(0.5/(1-0.5)); print(round(BF,1)) #  0.0 (Alpha), 0.0 (Delta),  0.0 (O-BA1)
		p = sum(crdf_obs_list[[h]] < crdf_ran_list[[h]])/length(crdf_obs_list[[h]]); BF = (p/(1-p))/(0.5/(1-0.5)); print(round(BF,1)) #  >99 (Alpha), >99 (Delta), 32.3 (O-BA1)
		p = sum(cpdf_obs_list[[h]] > cpdf_ran_list[[h]])/length(cpdf_obs_list[[h]]); BF = (p/(1-p))/(0.5/(1-0.5)); print(round(BF,1)) #  0.0 (Alpha), 0.0 (Delta),  0.1 (O-BA1)
		p = sum(cpdf_obs_list[[h]] < cpdf_ran_list[[h]])/length(cpdf_obs_list[[h]]); BF = (p/(1-p))/(0.5/(1-0.5)); print(round(BF,1)) #  >99 (Alpha), >99 (Delta), 19.0 (O-BA1)
	}

# 14. Investigating the covariates of the weighted diffusion coefficient and the transition rates

table_S1 = data.frame(matrix(nrow=3, ncol=6)); colnames(table_S1) = c("VOC","Weighted diffusion coefficient (95% HPD)","Transition rate among provinces (95% HPD)",
		   "Stringency index over the VOC dominance period (2.5th-97.5th percentile range)","Mobility index over the VOC dominance period (at the post code level)",
		   "Mobility index over the VOC dominance period (at the province level)"); table_S1[,"VOC"] = variants; WDC_estimates = read.csv("VOC_WDC_estimates.csv", head=T)
for (h in 1:length(variants))
	{
		vS = WDC_estimates[,h]; meanV = round(mean(vS)); hpd95 = round(HDInterval::hdi(vS)); vS = rep(NA, nberOfExtractionFiles)
		table_S1[h,"Weighted diffusion coefficient (95% HPD)"] = paste0(meanV," km\u00b2/day [",hpd95[1],", ",hpd95[2],"]")
		for (i in 1:nberOfExtractionFiles)
			{
				tab = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext/TreeExtractions_",i,".csv"), head=T)
				indices = which((!is.na(tab[,"startProvince"]))&(!is.na(tab[,"endProvince"])))
				vS[i] = sum(tab[indices,"startProvince"]!=tab[indices,"endProvince"])/dim(tab[indices,])[1]
			}
		meanV = round(mean(vS),2); hpd95 = round(hdi(vS),2)
		table_S1[h,"Transition rate among provinces (95% HPD)"] = paste0(meanV," [",hpd95[1],", ",hpd95[2],"]")
	}
stringency_index_data = read.csv("Stringency_index_OWinD/COVID-19_stringency_index.csv", head=T); stringency_index_dates = ymd(stringency_index_data[,"Day"])
for (h in 1:length(variants))
	{
		indices = which((stringency_index_dates >= dominance_windows[h,"startDate"])&(stringency_index_dates <= dominance_windows[h,"endDate"]))
		vS = stringency_index_data[indices,"Weighted.average.of.vaccinated.and.non.vaccinated"]
		meanV = round(mean(vS),1); percentile_range = round(quantile(vS,c(0.025,0.975)),1)
		table_S1[h,"Stringency index over the VOC dominance period (2.5th-97.5th percentile range)"] = paste0(meanV," [",percentile_range[1],", ",percentile_range[2],"]")
	}
geographic_distances = read.csv("Admin_pairwise_matrices/Post_codes/Geographic_distance.csv", head=T)
for (h in 1:length(variants))
	{
		mobility_data = read.csv(paste0("Admin_pairwise_matrices/Post_codes/FB_mobility_m_CV5_",h,".csv"), head=T)
		diag(mobility_data) = 0; mobility_index = round(sum(mobility_data*geographic_distances)/(as.numeric(dominance_windows[h,"endDate"]-dominance_windows[h,"startDate"])+1))
		table_S1[h,"Mobility index over the VOC dominance period (at the post code level)"] = paste0(mobility_index," pers/km/day")
	}
geographic_distances = read.csv("Admin_pairwise_matrices/Provinces/Geographic_distance.csv", head=T)
for (h in 1:length(variants))
	{
		mobility_data = read.csv(paste0("Admin_pairwise_matrices/Provinces/FB_mobility_m_CV5_",h,".csv"), head=T)
		diag(mobility_data) = 0; mobility_index = round(sum(mobility_data*geographic_distances)/(as.numeric(dominance_windows[h,"endDate"]-dominance_windows[h,"startDate"])+1))
		table_S1[h,"Mobility index over the VOC dominance period (at the province level)"] = paste0(mobility_index," pers/km/day")
	}
write.table(table_S1, "Table_S1_VOC_period.csv", row.names=F, quote=F, sep=";")

# 15. Investigating the association between patristic distances and connectivity or mobility metric

bootstraps = 1000; table_S2 = data.frame(matrix(nrow=9*length(admin_levels)*length(variants), ncol=7)); admin_levels = c("Post code","Province")
colnames(table_S2) = c("Admin level","VOC","metric","rS","rS_geo","ΔrS","% ΔrS >0"); counter = 0
for (g in 1:length(admin_levels))
	{
		for (h in 1:length(variants))
			{	
				if (g == 1)
					{
						distances = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/PostCodes.csv"), head=T)
						distances = distances[which(distances[,"postCode1"]!=distances[,"postCode2"]),]
					}
				if (g == 2)
					{
						distances = read.csv(paste0("All_BEAST_RRW_analyses/",variants[h],"/Provinces.csv"), head=T)
						distances = distances[which(distances[,"province1"]!=distances[,"province2"]),]
					}
				distances = distances[which(!is.na(distances[,"null_raster"])),]
				cladeIDs = unique(distances[,"cladeID"]); rS_null = rep(NA, bootstraps); rS_cmk1 = rep(NA, bootstraps); rS_cmk2 = rep(NA, bootstraps)
				rS_cmk3 = rep(NA, bootstraps); rS_cmk4 = rep(NA, bootstraps); rS_cmk5 = rep(NA, bootstraps); rS_cmk6 = rep(NA, bootstraps)
				for (i in 1:bootstraps)
					{
						indices = rep(NA, length(cladeIDs))
						for (j in 1:length(cladeIDs)) indices[j] = sample(which(distances[,"cladeID"]==cladeIDs[j]), 1)
						rS_null[i] = cor(distances[indices,"patristic"], distances[indices,"null_raster"], method="spearman")
						rS_cmk1[i] = cor(distances[indices,"patristic"], distances[indices,"connectivity_k10"], method="spearman")
						rS_cmk2[i] = cor(distances[indices,"patristic"], distances[indices,"connectivity_k100"], method="spearman")
						rS_cmk3[i] = cor(distances[indices,"patristic"], distances[indices,"connectivity_k1000"], method="spearman")
						rS_cmk4[i] = cor(distances[indices,"patristic"], distances[indices,"connectivity_k10000"], method="spearman")
						rS_cmk5[i] = cor(distances[indices,"patristic"], distances[indices,"connectivity_k100000"], method="spearman")
						rS_cmk6[i] = cor(distances[indices,"patristic"], distances[indices,"connectivity_k1000000"], method="spearman")
					}
				counter = counter+1; table_S2[counter,"Admin level"] = admin_levels[g]; table_S2[counter,"VOC"] = variants[h]; table_S2[counter,"metric"] = "connectivity (k=10)"
				vS = rS_cmk1; table_S2[counter,"rS"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				vS = rS_null; table_S2[counter,"rS_geo"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				dS = rS_cmk1-rS_null; table_S2[counter,"ΔrS"] = paste0(round(mean(dS),3)," [",round(quantile(dS,0.025),3),", ",round(quantile(dS,0.975),3),"]")
				table_S2[counter,"% ΔrS >0"] = paste0(round((sum(dS>0)/length(dS))*100,1))
				counter = counter+1; table_S2[counter,"Admin level"] = admin_levels[g]; table_S2[counter,"VOC"] = variants[h]; table_S2[counter,"metric"] = "connectivity (k=100)"
				vS = rS_cmk2; table_S2[counter,"rS"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				vS = rS_null; table_S2[counter,"rS_geo"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				dS = rS_cmk2-rS_null; table_S2[counter,"ΔrS"] = paste0(round(mean(dS),3)," [",round(quantile(dS,0.025),3),", ",round(quantile(dS,0.975),3),"]")
				table_S2[counter,"% ΔrS >0"] = paste0(round((sum(dS>0)/length(dS))*100,1))
				counter = counter+1; table_S2[counter,"Admin level"] = admin_levels[g]; table_S2[counter,"VOC"] = variants[h]; table_S2[counter,"metric"] = "connectivity (k=1000)"
				vS = rS_cmk3; table_S2[counter,"rS"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				vS = rS_null; table_S2[counter,"rS_geo"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				dS = rS_cmk3-rS_null; table_S2[counter,"ΔrS"] = paste0(round(mean(dS),3)," [",round(quantile(dS,0.025),3),", ",round(quantile(dS,0.975),3),"]")
				table_S2[counter,"% ΔrS >0"] = paste0(round((sum(dS>0)/length(dS))*100,1))
				counter = counter+1; table_S2[counter,"Admin level"] = admin_levels[g]; table_S2[counter,"VOC"] = variants[h]; table_S2[counter,"metric"] = "connectivity (k=10000)"
				vS = rS_cmk4; table_S2[counter,"rS"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				vS = rS_null; table_S2[counter,"rS_geo"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				dS = rS_cmk4-rS_null; table_S2[counter,"ΔrS"] = paste0(round(mean(dS),3)," [",round(quantile(dS,0.025),3),", ",round(quantile(dS,0.975),3),"]")
				table_S2[counter,"% ΔrS >0"] = paste0(round((sum(dS>0)/length(dS))*100,1))
				counter = counter+1; table_S2[counter,"Admin level"] = admin_levels[g]; table_S2[counter,"VOC"] = variants[h]; table_S2[counter,"metric"] = "connectivity (k=100000)"
				vS = rS_cmk5; table_S2[counter,"rS"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				vS = rS_null; table_S2[counter,"rS_geo"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				dS = rS_cmk5-rS_null; table_S2[counter,"ΔrS"] = paste0(round(mean(dS),3)," [",round(quantile(dS,0.025),3),", ",round(quantile(dS,0.975),3),"]")
				table_S2[counter,"% ΔrS >0"] = paste0(round((sum(dS>0)/length(dS))*100,1))
				counter = counter+1; table_S2[counter,"Admin level"] = admin_levels[g]; table_S2[counter,"VOC"] = variants[h]; table_S2[counter,"metric"] = "connectivity (k=1000000)"
				vS = rS_cmk6; table_S2[counter,"rS"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				vS = rS_null; table_S2[counter,"rS_geo"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				dS = rS_cmk6-rS_null; table_S2[counter,"ΔrS"] = paste0(round(mean(dS),3)," [",round(quantile(dS,0.025),3),", ",round(quantile(dS,0.975),3),"]")
				table_S2[counter,"% ΔrS >0"] = paste0(round((sum(dS>0)/length(dS))*100,1))
				distances = distances[which((!is.na(distances[,"mobility_5"]))&(distances[,"mobility_5"]>0)),]; cladeIDs = unique(distances[,"cladeID"])
				rS_dgeo = rep(NA, bootstraps); rS_mob1 = rep(NA, bootstraps); rS_mob5 = rep(NA, bootstraps); rS_mob9 = rep(NA, bootstraps)
				for (i in 1:bootstraps)
					{
						indices = rep(NA, length(cladeIDs))
						for (j in 1:length(cladeIDs)) indices[j] = sample(which(distances[,"cladeID"]==cladeIDs[j]), 1)
						rS_dgeo[i] = cor(distances[indices,"patristic"], distances[indices,"geographic"], method="spearman")
						rS_mob1[i] = cor(distances[indices,"patristic"], -distances[indices,"mobility_1"], method="spearman")
						rS_mob5[i] = cor(distances[indices,"patristic"], -distances[indices,"mobility_5"], method="spearman")
						rS_mob9[i] = cor(distances[indices,"patristic"], -distances[indices,"mobility_9"], method="spearman")
					}		
				counter = counter+1; table_S2[counter,"Admin level"] = admin_levels[g]; table_S2[counter,"VOC"] = variants[h]; table_S2[counter,"metric"] = "mobility metric (1)"
				vS = rS_mob1; table_S2[counter,"rS"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				vS = rS_dgeo; table_S2[counter,"rS_geo"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				dS = rS_mob1-rS_dgeo; table_S2[counter,"ΔrS"] = paste0(round(mean(dS),3)," [",round(quantile(dS,0.025),3),", ",round(quantile(dS,0.975),3),"]")
				table_S2[counter,"% ΔrS >0"] = paste0(round((sum(dS>0)/length(dS))*100,1))
				counter = counter+1; table_S2[counter,"Admin level"] = admin_levels[g]; table_S2[counter,"VOC"] = variants[h]; table_S2[counter,"metric"] = "mobility metric (5)"
				vS = rS_mob5; table_S2[counter,"rS"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				vS = rS_dgeo; table_S2[counter,"rS_geo"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				dS = rS_mob5-rS_dgeo; table_S2[counter,"ΔrS"] = paste0(round(mean(dS),3)," [",round(quantile(dS,0.025),3),", ",round(quantile(dS,0.975),3),"]")
				table_S2[counter,"% ΔrS >0"] = paste0(round((sum(dS>0)/length(dS))*100,1))
				counter = counter+1; table_S2[counter,"Admin level"] = admin_levels[g]; table_S2[counter,"VOC"] = variants[h]; table_S2[counter,"metric"] = "mobility metric (9)"
				vS = rS_mob9; table_S2[counter,"rS"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				vS = rS_dgeo; table_S2[counter,"rS_geo"] = paste0(round(mean(vS),3)," [",round(quantile(vS,0.025),3),", ",round(quantile(vS,0.975),3),"]")
				dS = rS_mob9-rS_dgeo; table_S2[counter,"ΔrS"] = paste0(round(mean(dS),3)," [",round(quantile(dS,0.025),3),", ",round(quantile(dS,0.975),3),"]")
				table_S2[counter,"% ΔrS >0"] = paste0(round((sum(dS>0)/length(dS))*100,1))
			}
	}
write.table(table_S2, "Table_S2_rS_patristic.csv", row.names=F, quote=F, sep=";")

# 16. Investigating the association between the connectivity and viral lineage diffusion velocity

kS = c(10,100,1000); options(scipen=9)

	# 16.1. Using a post hoc approach (statistic Q1 in Dellicour et al. 2025, PNAS)

friction_raster = raster("2015_friction_raster.tif")
for (h in 1:length(variants))
	{
		outputName = paste0("Q_statistic_test_seraphim/",variants[h])
		localTreesDirectory = paste0("All_BEAST_RRW_analyses/",variants[h],"/All_clades_ext")
		envVariables = list(); resistances = list()
		for (i in 1:length(kS))
			{
				r = friction_raster; r[] = ((r[]/max(r[],na.rm=T))*kS[i])+1
				names(r) = paste0("friction_k",kS[i]); envVariables[[i]] = r; resistances[[i]] = TRUE
			}
		pathModel = 3; fourCells = FALSE; nberOfRandomisations = 1; randomProcedure = 3; nberOfCores = 10; simulations = FALSE; randomisations = TRUE
		spreadFactors(localTreesDirectory, nberOfExtractionFiles, envVariables, pathModel, resistances, fourCells, nberOfRandomisations,
					  randomProcedure, outputName, showingPlots, nberOfCores, simulations, randomisations)
	}
for (h in 1:length(variants))
	{
		for (i in 1:length(kS))
			{
				Q_obs = read.table(paste0("Q_statistic_test_seraphim/",variants[h],"_linear_regression_results.txt"), head=T)[,paste0("LR2_Q_friction_k",kS[i],"_R")]
				cat(variants[h],", with k = ",kS[i],":\tp(Q > 0) = ",sum(Q_obs>0)/length(Q_obs),"\n",sep="") # p(Q > 0) = 0 (except 0.01 for Delta with k = 10)
			}
	}

	# 16.2. Using a prior-informed approach (statistic Q3 in Dellicour et al. 2025, PNAS)

rSquared = function(x, y)
	{
		return(cor(x,y)^2) # identical to summary(lm(y~x))$r.squared for a simple regression
	}
squareMdsDistances = function(tab)
	{
		startPoints = as.matrix(tab[,paste0("start_MDS",1:10)]); endPoints = as.matrix(tab[,paste0("end_MDS",1:10)])
		return(rowSums((endPoints-startPoints)^2)) # squared Euclidean distances in the 10 MDS dimensions
	}
results_2 = matrix(nrow=length(variants)*length(kS), ncol=5); colnames(results_2) = c("VOC","k","CS_Q","CS_pQ","CS_BF")
mdsColumns = c("length",paste0("start_MDS",1:10),paste0("end_MDS",1:10)); cc = 0
for (h in 1:length(variants))
	{
		nullR2 = rep(NA, nberOfExtractionFiles) # read once per variant, not once per value of k
		for (j in 1:nberOfExtractionFiles)
			{
				tab = data.table::fread(paste0("All_BEAST_RRW_analyses/MDS/",variants[h],"/Null/All_clades_ext/TreeExtractions_",j,".csv"), select=mdsColumns, showProgress=F)
				nullR2[j] = rSquared(squareMdsDistances(tab), 4*tab[,"length"][[1]])
			}
		for (i in 1:length(kS))
			{
				cc = cc+1; results_2[cc,"VOC"] = variant_names[h]; results_2[cc,"k"] = kS[i]
				envDirectory = paste0("All_BEAST_RRW_analyses/MDS/",variants[h],"/k",kS[i],"/All_clades_ext")
				if (length(list.files(envDirectory, pattern="^TreeExtractions_")) < nberOfExtractionFiles)
					{
						cat("Skipping ",variants[h],", k = ",kS[i],": incomplete extraction files\n",sep=""); next
					}
				results_1 = matrix(nrow=nberOfExtractionFiles, ncol=2); colnames(results_1) = c("CS_R2_null","CS_R2_env")
				results_1[,"CS_R2_null"] = nullR2
				for (j in 1:nberOfExtractionFiles)
					{
						tab = data.table::fread(paste0(envDirectory,"/TreeExtractions_",j,".csv"), select=mdsColumns, showProgress=F)
						results_1[j,"CS_R2_env"] = rSquared(squareMdsDistances(tab), 4*tab[,"length"][[1]])
					}
				vS = results_1[,"CS_R2_env"]-results_1[,"CS_R2_null"]; hds = round(HDInterval::hdi(vS)[1:2],3); meanV = mean(vS)
				results_2[cc,"CS_Q"] = paste0(round(meanV,3)," [",hds[1],", ",hds[2],"]")
				p = sum(results_1[,"CS_R2_env"]>results_1[,"CS_R2_null"])/dim(results_1)[1]
				results_2[cc,"CS_pQ"] = p; results_2[cc,"CS_BF"] = round(p/(1-p),1)
			}
	}
print(results_2)

# 17. Investigating the covariates associated with the lineage dispersal frequency among provinces

glm_directory = "All_BEAST_GLM_analyses"; burnIn = 0.1
predictor_names = c("Geographic_distance"="Geographic distance", "population_size_origin"="Population size origin",
					"population_size_destination"="Population size destination", "Connectivity_k1000"="Connectivity",
					"FB_mobility_m_CV5_1"="Human mobility", "FB_mobility_m_CV5_2"="Human mobility", "FB_mobility_m_CV5_3"="Human mobility")
predictor_order = c("Population size origin","Population size destination","Geographic distance","Connectivity","Human mobility")
analysis_types = c("Multivariate","Univariate"); univariate_folders = c("Pop_sizes","Geo_distance","FB_mobility","Connectivity")
getPredictorsFromXML = function(xmlFile)
	{
		xml = scan(xmlFile, what="", sep="\n", quiet=T)
		index1 = which(grepl("<designMatrix id=\"location.designMatrix\"", xml))
		index2 = which(grepl("</designMatrix>", xml)); index2 = index2[which(index2 > index1)[1]]
		block = xml[index1:index2]; block = block[which(grepl("<parameter id=\"location.", block))]
		ids = gsub(".*<parameter id=\"location\\.([^\"]*)\".*", "\\1", block)
		return(as.character(predictor_names[ids]))
	}
getPriorProportion = function(xmlFile)
	{
		xml = scan(xmlFile, what="", sep="\n", quiet=T)
		line = xml[which(grepl("location.proportion", xml) & grepl("value=", xml))[1]]
		return(as.numeric(gsub(".*value=\"([0-9.eE-]*)\".*", "\\1", line)))
	}
glm_results = matrix(nrow=0, ncol=8); glm_coefficients = list()
colnames(glm_results) = c("analysis","VOC","predictor","PP","BF","mean","HPD_lower","HPD_upper")
for (a in 1:length(analysis_types))
	{
		for (h in 1:length(variants))
			{
				if (analysis_types[a] == "Multivariate")
					{
						directories = paste0(glm_directory,"/Multivariate_analyses/",variants[h]); logNames = "All_clades"
					}	else	{
						directories = paste0(glm_directory,"/Univariate_analyses/",variants[h],"/",univariate_folders); logNames = "All_tree_clades"
					}
				for (d in 1:length(directories))
					{
						xmlFile = paste0(directories[d],"/",logNames,".xml"); logFile = paste0(directories[d],"/",logNames,"_2.log")
						if ((!file.exists(xmlFile))|(!file.exists(logFile)))
							{
								cat("Skipping ",directories[d],": missing XML or log file\n",sep=""); next
							}
						predictors = getPredictorsFromXML(xmlFile); q = getPriorProportion(xmlFile)
						priorOdds = q/(1-q) # prior odds of inclusion of a single predictor
						tab = data.table::fread(logFile, showProgress=F)
						tab = tab[ceiling(burnIn*dim(tab)[1]):dim(tab)[1],] # discarding the burn-in
						for (p in 1:length(predictors))
							{
								suffix = ifelse(length(predictors) == 1, "", as.character(p))
								indicators = tab[[paste0("location.coefIndicators",suffix)]]
								coefficients = tab[[paste0("location.coefficients",suffix)]]
								vS = coefficients[which(indicators == 1)] # coefficients conditional on inclusion
								PP = mean(indicators); BF = (PP/(1-PP))/priorOdds
								hpd = HDInterval::hdi(vS)[1:2]
								glm_results = rbind(glm_results, c(analysis_types[a], variant_names[h], predictors[p],
																   round(PP,3), signif(BF,3), round(mean(vS),3), round(hpd[1],3), round(hpd[2],3)))
								glm_coefficients[[paste0(analysis_types[a],"_",variants[h],"_",predictors[p])]] = vS
							}
					}
			}
	}
print(glm_results)

pdf("Figure_5_NEW.pdf", width=11, height=3.5) # dev.new(width=11, height=3.5)
par(oma=c(1.3,0,0,0), mar=c(2.2,10.5,1.3,0.5), mgp=c(1.2,0.2,0), lwd=0.4, col="gray30", col.axis="gray30", fg="gray30")
violinWidth = 0.13; voc_offsets = c(0.29,0,-0.29) # offsets slightly larger than the violin half-width,
# so that the three violins of a predictor are separated instead of touching each other
xMax = 0 # the range of the x-axis is taken from the violins themselves, so that none of them gets truncated
for (i in 1:length(glm_coefficients)) xMax = max(xMax, max(abs(range(density(glm_coefficients[[i]])$x))))
xMax = ceiling(xMax*20)/20; xMin = -xMax # symmetric range, rounded outwards to the next 0.05 (-1.3 to 1.3)
layout(matrix(c(1,2),1,2), widths=c(6.5,4.5)) # widths chosen so that both plotting regions are 4.3 inches wide,
											  # the first panel also carrying the 10.5 margin lines of the predictor labels
for (a in 1:length(analysis_types))
	{
		if (a == 2) par(mar=c(2.2,0.5,1.3,0.5))
		plot(0, 0, col=NA, axes=F, ann=F, xlim=c(xMin,xMax), ylim=c(0.5,length(predictor_order)+0.5))
		for (i in 1:length(predictor_order)) lines(c(xMin,xMax), rep(i,2), lwd=0.3, col="gray85")
		lines(c(0,0), c(0.35,length(predictor_order)+0.65), lwd=0.6, lty=2, col="gray30")
		for (i in 1:length(predictor_order))
			{
				y0 = length(predictor_order)-i+1 # the predictors are reported from top to bottom
				for (h in 1:length(variants))
					{
						vS = glm_coefficients[[paste0(analysis_types[a],"_",variants[h],"_",predictor_order[i])]]
						if (is.null(vS)) next
						yy = y0+voc_offsets[h]; dens = density(vS)
						ww = (dens$y/max(dens$y))*violinWidth
						polygon(c(dens$x,rev(dens$x)), c(yy+ww,rev(yy-ww)), col=variantColours2[h], border=variantColours1[h], lwd=0.5)
						index = which((glm_results[,"analysis"] == analysis_types[a])&(glm_results[,"VOC"] == variant_names[h])
									  &(glm_results[,"predictor"] == predictor_order[i]))
						BF = as.numeric(glm_results[index,"BF"])
						if (!is.na(BF))
							{
								text1 = ifelse(BF > 99, "BF > 99", paste0("BF = ",signif(BF,2))) # two significant digits, so that
								# a BF far below 1 (a predictor excluded from virtually every sampled state) remains readable
								labelWidth = strwidth(text1, cex=0.75) # measured, so that a label never runs out of the panel
								if (mean(vS) < 0) # the label is reported on the side of the violin that is away from zero
									{
										xx = min(dens$x)-0.03; adj = 1
										if ((xx-labelWidth) < xMin) { xx = max(dens$x)+0.03; adj = 0 }
									}	else	{
										xx = max(dens$x)+0.03; adj = 0
										if ((xx+labelWidth) > xMax) { xx = min(dens$x)-0.03; adj = 1 }
									}
								text(xx, yy, text1, cex=0.75, col="gray30", adj=c(adj,0.4))
							}
					}
			}
		axis(side=1, cex.axis=0.9, lwd=0.4, lwd.tick=0.4, tck=-0.025, col="gray30", col.axis="gray30", mgp=c(0,0.35,0), at=seq(-1,1,0.5))
		if (a == 1)
			{
				axis(side=2, cex.axis=0.9, lwd=0, lwd.tick=0, tck=0, col.axis="gray30", mgp=c(0,0.45,0), las=1,
					 at=length(predictor_order):1, labels=predictor_order)
			}
		mtext(analysis_types[a], side=3, line=0.1, cex=0.8, col="gray30")
		mtext(bquote(bold(.(LETTERS[a]))), side=3, at=xMin, line=0.1, cex=0.9, col="gray30", adj=0)
		if (a == 2) # the upper left corner of the second panel is the only area free of violins
			{
				legend(x=xMin+0.02, y=length(predictor_order)+0.55, variant_names, text.col="gray30", pch=16, pt.cex=1.5,
					   col=variantColours2, box.lty=0, cex=0.8, x.intersp=0.9, y.intersp=1.1)
				legend(x=xMin+0.02, y=length(predictor_order)+0.55, variant_names, text.col=rgb(0,0,0,0), pch=1, pt.cex=1.5,
					   col=variantColours1, box.lty=0, cex=0.8, pt.lwd=0.8, x.intersp=0.9, y.intersp=1.1)
			}
	}
mtext("GLM coefficient (conditional on inclusion)", side=1, outer=T, line=0.1, cex=0.95, col="gray30")
dev.off()

# 18. Estimating and comparing the patterns of transition rates between different age categories

age_breaks = c(0,20,40,60,80,120); age_labels = c("0-20","20-40","40-60","60-80","80+")
genomeLength = 29903 # length of the SARS-CoV-2 genome (in nucleotides)
substitutionRate = 8*10^-4 # substitution rate in substitutions/site/year, i.e. the rate used for the TreeTime calibration
maximumNberOfSNPs = 5 # maximum pairwise genetic distance considered by Lefrancq et al. for SARS-CoV-2
samplingIntervalMax = 0.08 # maximum sampling time difference within a pair (~29 days, i.e. ~4 generations)
nberOfBootstraps = 0 # see below: the bootstrap replicates cannot be made consistent with the within-clade restriction
distance_breaks = seq(0,maximumNberOfSNPs,1) # the five bins of one substitution each used by Lefrancq et al.
ratesToYears = substitutionRate*genomeLength # one substitution corresponds to 1/(substitutionRate*genomeLength) year,
	# i.e. ~15.3 days: a rate expressed per substitution is thus multiplied by ~23.9 to be expressed per year
nberOfBinsToFit = length(distance_breaks)-1 # five bins, as in Lefrancq et al.
constraints = c("clade","province","postCode") # see the section 18.3 (the clade constraint always applies)
constraint_names = c("same introduction clade","same clade and province","same clade and post code")
panel_constraints = c("clade","province"); panel_names = c("Country","Province") # the two constraints reported graphically
reusingResults = TRUE # the fits are long to run and are therefore all cached on the disk
if (!file.exists("Age_categories_analyses/Results")) dir.create("Age_categories_analyses/Results")

	# 18.1. Loading the metadata and defining the age categories of each VOC

age_categories = list(); collection_dates = list(); clade_IDs = list(); provinces = list(); post_codes = list()
for (h in 1:length(variants))
	{
		metadata = read.csv(paste0("Age_categories_analyses/",variants[h],"/Metadata.csv"), head=T, sep=";")
		ages = rep(NA, dim(metadata)[1])
		for (i in 1:dim(metadata)[1])
			{
				fields = unlist(strsplit(gsub(",",".",metadata[i,"patient_age"])," "))
				value = suppressWarnings(as.numeric(fields[1]))
				if (!is.na(value))
					{
						if (length(fields) > 1)
							{
								if (fields[2] == "months") value = value/12
								if (fields[2] == "wk") value = value/52
								if (fields[2] == "days") value = value/365
							}
						ages[i] = value
					}
			}
		ages[which(ages > max(age_breaks))] = NA # discarding the aberrant values (2021, 2021 and 121)
		age_categories[[h]] = cut(ages, age_breaks, labels=age_labels, right=F)
		collection_dates[[h]] = as.numeric(metadata[,"collection_date"]) # collection dates already expressed in decimal years
		clade_IDs[[h]] = metadata[,"clade_id"] # introduction clade, i.e. independent introduction event into Belgium
		provinces[[h]] = metadata[,"province"]; post_codes[[h]] = metadata[,"post_code"]
		names(age_categories[[h]]) = metadata[,"strain"]; names(collection_dates[[h]]) = metadata[,"strain"]
		names(clade_IDs[[h]]) = metadata[,"strain"]
		names(provinces[[h]]) = metadata[,"strain"]; names(post_codes[[h]]) = metadata[,"strain"]
		cat(paste0("	",variant_names[h],": ",length(which(!is.na(age_categories[[h]])))," sequences with an age out of ",dim(metadata)[1],"\n"))
		cat(paste0("	",paste(age_labels,table(age_categories[[h]]),sep=": ",collapse=", "),"\n"))
	}

	# 18.2. Loading the maximum likelihood trees and assigning the age categories to their tips

trees = list(); traits = list(); times = list()
for (h in 1:length(variants))
	{
		tree = ape::read.tree(paste0("Age_categories_analyses/",variants[h],"/ML_MAPLE.tre"))
		tree$edge.length = tree$edge.length*genomeLength # branch lengths from substitutions per site to substitutions
		indices = match(tree$tip.label, names(age_categories[[h]])) # "NA" for all the non-Belgian tips
		traits[[h]] = age_categories[[h]][indices]; times[[h]] = collection_dates[[h]][indices]
		trees[[h]] = tree # these ML trees were estimated on global data sets, Belgian sequences only
		cat(paste0("	",variant_names[h],": ",length(tree$tip.label)," tips, ",length(which(!is.na(traits[[h]])))," of which with an age category\n"))
	}

	# 18.3. Computing the within- and between-age category pairwise distance histograms

countAvailablePairs = function(groups, categoryCodes, timesOfTips, indices)
	{
		n_pairs = matrix(0, nrow=length(age_labels), ncol=length(age_labels))
		row.names(n_pairs) = age_labels; colnames(n_pairs) = age_labels
		uniqueGroups = unique(groups[indices])
		for (i in 1:length(uniqueGroups))
			{
				selected = indices[which(groups[indices] == uniqueGroups[i])]
				if (length(selected) > 1)
					{
						for (j in 1:(length(selected)-1))
							{
								for (k in (j+1):length(selected))
									{
										if (abs(timesOfTips[selected[j]]-timesOfTips[selected[k]]) <= samplingIntervalMax)
											{
												c1 = categoryCodes[selected[j]]; c2 = categoryCodes[selected[k]]
												n_pairs[c1,c2] = n_pairs[c1,c2]+1
												if (c1 != c2) n_pairs[c2,c1] = n_pairs[c2,c1]+1
											}
									}
							}
					}
			}
		return(n_pairs)
	}
setAvailablePairs = function(hists, n_pairs, scalingFactor)
	{
		for (i in 1:dim(hists$pair_mat)[1])
			{
				category1 = hists$pair_mat[i,1]; category2 = hists$pair_mat[i,2]
				hists$pair_hists$n_within_a[i] = max(1, round(scalingFactor*n_pairs[category1,category1]))
				hists$pair_hists$n_within_b[i] = max(1, round(scalingFactor*n_pairs[category2,category2]))
				hists$pair_hists$n_between[i] = max(1, round(scalingFactor*n_pairs[category1,category2]))
			}
		return(hists)
	}
histograms = list()
for (h in 1:length(variants))
	{
		distances = NULL; histograms[[h]] = list()
		for (c in 1:length(constraints))
			{
				fileName = paste0("Age_categories_analyses/Results/Histogram_",variants[h],"_",constraints[c],".rds")
				if ((reusingResults)&(file.exists(fileName)))
					{
						histograms[[h]][[c]] = readRDS(fileName)
					}	else	{
						if (is.null(distances))
							{
								tree = ape::drop.tip(trees[[h]], trees[[h]]$tip.label[which(is.na(traits[[h]]))])
								ages_of_tips = age_categories[[h]][tree$tip.label]; times_of_tips = collection_dates[[h]][tree$tip.label]
								clades_of_tips = clade_IDs[[h]][tree$tip.label]; categoryCodes = match(as.character(ages_of_tips), age_labels)
								provinces_of_tips = provinces[[h]][tree$tip.label]; postCodes_of_tips = post_codes[[h]][tree$tip.label]
								distances = ape::cophenetic.phylo(tree); distances[which(distances == 0)] = 1E-20
								distances[which(distances > max(distance_breaks))] = 0; distances[lower.tri(distances)] = 0; diag(distances) = 0
								distances = Matrix::Matrix(distances, sparse=T)
							}
						if (constraints[c] == "clade") groups_of_tips = clades_of_tips
						if (constraints[c] == "province") groups_of_tips = paste0(clades_of_tips,"_",provinces_of_tips)
						if (constraints[c] == "postCode") groups_of_tips = paste0(clades_of_tips,"_",postCodes_of_tips)
						distances_c = distances; pairs = Matrix::summary(distances_c)
						indices = which((groups_of_tips[pairs[,"i"]] != groups_of_tips[pairs[,"j"]])|(abs(times_of_tips[pairs[,"i"]]-times_of_tips[pairs[,"j"]]) > samplingIntervalMax))
						distances_c@x[indices] = 0; distances_c = Matrix::drop0(distances_c)
						hists = pairate::compute_histograms_from_dist(dist_mat=distances_c, traits=ages_of_tips, times=times_of_tips, demes=age_labels,
											 hist_dist_min_max=c(0,max(distance_breaks)), hist_break_method="Manual", first_bin_npairs=distance_breaks,
											 max_n_bins=nberOfBinsToFit, collection_time_diff_max=samplingIntervalMax, bootstrap=nberOfBootstraps, verbose=T)
						n_pairs = countAvailablePairs(groups_of_tips, categoryCodes, times_of_tips, 1:length(groups_of_tips))
						histograms[[h]][[c]] = setAvailablePairs(hists, n_pairs, 1)
						saveRDS(histograms[[h]][[c]], fileName)
					}
				cat(paste0("	",variant_names[h]," (",constraint_names[c],"): ",dim(Matrix::summary(histograms[[h]][[c]]$data_all[[2]]))[1],
					" pairs retained, ",sum(histograms[[h]][[c]]$pair_hists$n_between)," between-category pairs sampled <",samplingIntervalMax," year apart\n"))
			}
	}

	# 18.4. Fitting and comparing the "ER" and "SYM" CTMC transition rate models

pair_labels = c(); deme_pairs = c()
for (i in 1:(length(age_labels)-1))
	{
		for (j in (i+1):length(age_labels))
			{
				pair_labels = c(pair_labels, paste0(age_labels[i]," / ",age_labels[j])); deme_pairs = rbind(deme_pairs, cbind(i,j))
			}
	}
fitTransitionModel = function(hists, model, fileName)
	{
		if (!is.null(fileName))
			{
				if ((reusingResults)&(file.exists(fileName))) return(readRDS(fileName))
			}
		fit = pairate::fit_hist_model(precomputed_hists=hists, model=model, bootstrap=0,
			  n_bins_to_fit=rep(nberOfBinsToFit,dim(hists$pair_mat)[1]), chains=3, parallel_chains=3,
			  iter_warmup=2000, iter_sampling=2000, refresh=0, verbose=F)
		if (!is.null(fileName)) saveRDS(fit, fileName)
		return(fit)
	}
fits_ER = list(); fits_SYM = list(); rates_table = c()
delta_WAICs = matrix(nrow=length(variants), ncol=length(constraints))
row.names(delta_WAICs) = variant_names; colnames(delta_WAICs) = constraints
for (h in 1:length(variants))
	{
		fits_ER[[h]] = list(); fits_SYM[[h]] = list()
		for (c in 1:length(constraints))
			{
				models = c("ER","SYM")
				for (i in 1:2)
					{
						fileName = paste0("Age_categories_analyses/Results/Fit_",models[i],"_",variants[h],"_",constraints[c],".rds")
						fit = fitTransitionModel(histograms[[h]][[c]], models[i], fileName)
						if (models[i] == "ER") fits_ER[[h]][[c]] = fit
						if (models[i] == "SYM") fits_SYM[[h]][[c]] = fit
					}
				cat(paste0("\n	",variant_names[h]," (",constraint_names[c],"):\n")); pairate::print_diagnostics(fits_SYM[[h]][[c]])
				waic_ER = pairate::compute_waic(fits_ER[[h]][[c]]); waic_SYM = pairate::compute_waic(fits_SYM[[h]][[c]])
				delta_WAICs[h,c] = waic_ER$waic-waic_SYM$waic
				cat(paste0("WAIC: ",round(waic_ER$waic,1)," (ER) vs. ",round(waic_SYM$waic,1)," (SYM)\n"))
				estimates = pairate::print_estimates(fits_SYM[[h]][[c]])
				if (!all(gsub(" / ","-",pair_labels) == as.character(estimates[,"demes"]))) stop("Unexpected ordering of the estimated transition rates")
				tab = cbind(rep(constraints[c],dim(estimates)[1]), rep(variant_names[h],dim(estimates)[1]), as.character(estimates[,"demes"]),
							round(ratesToYears*estimates[,"median"],3), round(ratesToYears*estimates[,"lo_ci"],3), round(ratesToYears*estimates[,"hi_ci"],3))
				colnames(tab) = c("constraint","VOC","age_categories","rate_median","rate_lower_CI","rate_higher_CI"); rates_table = rbind(rates_table, tab)
			}
	}
write.table(rates_table, "Age_categories_analyses/Results/Transition_rate_ages.csv", row.names=F, quote=F, sep=";")
print(round(delta_WAICs,1))

	# 18.5. Is the absence of signal at the post code level only a power issue?

nberOfSubsamplings = 10; set.seed(1)
fileName = "Age_categories_analyses/Results/Diagnostic_subsampling.csv"
if ((reusingResults)&(file.exists(fileName)))
	{
		subsampling_table = read.csv(fileName, head=T, sep=";")
	}	else	{
		subsampling_table = c()
		for (h in 1:length(variants))
			{
				pairs = Matrix::summary(histograms[[h]][[3]]$data_all[[2]]) # post code constraint
				ids = histograms[[h]][[3]]$data_all[[1]][,"id"]
				targetNberOfSequences = length(unique(c(ids[pairs[,"i"]],ids[pairs[,"j"]])))
				metadata_of_tips = histograms[[h]][[2]]$data_all[[1]]; distances = histograms[[h]][[2]]$data_all[[2]] # province constraint
				pairs = Matrix::summary(distances); ids = metadata_of_tips[,"id"]
				indices = which(ids%in%unique(c(ids[pairs[,"i"]],ids[pairs[,"j"]])))
				ages_of_tips = metadata_of_tips[,"traits"]; names(ages_of_tips) = ids
				times_of_tips = metadata_of_tips[,"time"]; names(times_of_tips) = ids
				groups_of_tips = paste0(clade_IDs[[h]][ids],"_",provinces[[h]][ids]); names(groups_of_tips) = ids
				categoryCodes = match(as.character(ages_of_tips), age_labels)
				for (r in 1:nberOfSubsamplings)
					{
						selected = sort(sample(indices, min(targetNberOfSequences,length(indices)), replace=F)) # sorted to keep the upper triangle
						hists_r = pairate::compute_histograms_from_dist(dist_mat=distances[selected,selected], traits=ages_of_tips, times=times_of_tips,
											demes=age_labels, hist_dist_min_max=c(0,max(distance_breaks)), hist_break_method="Manual",
											first_bin_npairs=distance_breaks, max_n_bins=nberOfBinsToFit, collection_time_diff_max=samplingIntervalMax,
											bootstrap=0, verbose=F)
						n_pairs = countAvailablePairs(groups_of_tips, categoryCodes, times_of_tips, selected)
						hists_r = setAvailablePairs(hists_r, n_pairs, 1)
						waics = rep(NA, 2); models = c("ER","SYM")
						for (i in 1:2) waics[i] = pairate::compute_waic(fitTransitionModel(hists_r, models[i], NULL))$waic
						tab = cbind(variant_names[h], r, targetNberOfSequences, dim(Matrix::summary(hists_r$data_all[[2]]))[1],
									round(waics[1],1), round(waics[2],1), round(waics[1]-waics[2],1))
						colnames(tab) = c("VOC","replicate","nberOfSequences","nberOfPairs","WAIC_ER","WAIC_SYM","delta_WAIC")
						subsampling_table = rbind(subsampling_table, tab)
					}
			}
		write.table(subsampling_table, fileName, row.names=F, quote=F, sep=";")
	}
for (h in 1:length(variants))
	{
		indices = which(subsampling_table[,"VOC"] == variant_names[h]); deltas = as.numeric(subsampling_table[indices,"delta_WAIC"])
		cat(paste0("	",variant_names[h],": delta WAIC (ER-SYM) on ",nberOfSubsamplings," subsamples of ",
			   subsampling_table[indices,"nberOfSequences"][1]," sequences (",round(mean(as.numeric(subsampling_table[indices,"nberOfPairs"]))),
			   " pairs on average): median ",round(median(deltas),1)," [",round(min(deltas),1),"-",round(max(deltas),1),"]\n"))
	}

	# 18.6. Repeating the analyses on pairs subsampled to the smallest number available across the VOCs

nberOfPairSubsamplings = 3; set.seed(2)
subsampled_rate_draws = list(); subsampled_ER_draws = list()
for (p in 1:length(panel_constraints))
	{
		c = which(constraints == panel_constraints[p])
		nberOfPairs = rep(NA, length(variants))
		for (h in 1:length(variants)) nberOfPairs[h] = dim(Matrix::summary(histograms[[h]][[c]]$data_all[[2]]))[1]
		targetNberOfPairs = min(nberOfPairs)
		cat(paste0("	",panel_names[p],": ",paste(variant_names,nberOfPairs,sep=" = ",collapse=", "),", subsampled to ",targetNberOfPairs," pairs\n"))
		subsampled_rate_draws[[p]] = list(); subsampled_ER_draws[[p]] = list()
		for (h in 1:length(variants))
			{
				fileName = paste0("Age_categories_analyses/Results/Fit_subsampled_",variants[h],"_",panel_constraints[p],".rds")
				if ((reusingResults)&(file.exists(fileName)))
					{
						draws = readRDS(fileName)
					}	else	{
						metadata_of_tips = histograms[[h]][[c]]$data_all[[1]]; distances = histograms[[h]][[c]]$data_all[[2]]
						ids = metadata_of_tips[,"id"]; pairs = Matrix::summary(distances)
						ages_of_tips = metadata_of_tips[,"traits"]; names(ages_of_tips) = ids
						times_of_tips = metadata_of_tips[,"time"]; names(times_of_tips) = ids
						if (panel_constraints[p] == "clade") groups_of_tips = as.character(clade_IDs[[h]][ids])
						if (panel_constraints[p] == "province") groups_of_tips = paste0(clade_IDs[[h]][ids],"_",provinces[[h]][ids])
						names(groups_of_tips) = ids; categoryCodes = match(as.character(ages_of_tips), age_labels)
						n_pairs = countAvailablePairs(groups_of_tips, categoryCodes, times_of_tips, 1:length(ids))
						scalingFactor = targetNberOfPairs/nberOfPairs[h]
						draws = list(SYM=matrix(nrow=0, ncol=length(pair_labels)), ER=matrix(nrow=0, ncol=1))
						for (r in 1:nberOfPairSubsamplings)
							{
								kept = sort(sample(1:dim(pairs)[1], targetNberOfPairs, replace=F))
								distances_r = Matrix::sparseMatrix(i=pairs[kept,"i"], j=pairs[kept,"j"], x=pairs[kept,"x"],
											  dims=dim(distances), dimnames=dimnames(distances))
								hists_r = pairate::compute_histograms_from_dist(dist_mat=distances_r, traits=ages_of_tips, times=times_of_tips,
													demes=age_labels, hist_dist_min_max=c(0,max(distance_breaks)), hist_break_method="Manual",
													first_bin_npairs=distance_breaks, max_n_bins=nberOfBinsToFit,
													collection_time_diff_max=samplingIntervalMax, bootstrap=0, verbose=F)
								hists_r = setAvailablePairs(hists_r, n_pairs, scalingFactor)
								draws$SYM = rbind(draws$SYM, as.matrix(fitTransitionModel(hists_r, "SYM", NULL)$chains$rates))
								draws$ER = rbind(draws$ER, as.matrix(fitTransitionModel(hists_r, "ER", NULL)$chains$rates))
							}
						saveRDS(draws, fileName)
					}
				subsampled_rate_draws[[p]][[h]] = draws$SYM; subsampled_ER_draws[[p]][[h]] = draws$ER
			}
	}

	# 18.7. Visualising the transition rates estimated between the different age categories

plotTransitionRates = function(fileName, rate_draws, ER_draws)
	{
		voc_offsets = c(-0.255,0,0.255); boxWidth = 0.10; stapleWidth = 0.05; yMin = Inf; yMax = -Inf
		for (p in 1:length(panel_constraints))
			{
				for (h in 1:length(variants))
					{
						vS = ratesToYears*rate_draws[[p]][[h]]
						yMin = min(yMin, min(apply(vS, 2, quantile, 0.025))); yMax = max(yMax, max(apply(vS, 2, quantile, 0.975)))
					}
			}
		yMin = 10^floor(log10(yMin)); ats = 10^seq(log10(yMin), ceiling(log10(yMax)), 1); ats = ats[ats<=yMax]
		pdf(fileName, width=11, height=4.2) # dev.new(width=11, height=4.2)
		par(oma=c(0,0,0,0), mar=c(5.5,4.0,1.3,0.5), mgp=c(1.2,0.2,0), lwd=0.4, col="gray30", col.axis="gray30", fg="gray30")
		layout(matrix(c(1,2),1,2), widths=c(5.75,5.25))
		for (p in 1:length(panel_constraints))
			{
				if (p == 2) par(mar=c(5.5,1.5,1.3,0.5))
				plot(0, 0, col=NA, axes=F, ann=F, xlim=c(0.4,length(pair_labels)+0.6), ylim=log10(c(yMin,yMax)))
				for (i in 1:length(ats)) lines(c(0.4,length(pair_labels)+0.6), rep(log10(ats[i]),2), lwd=0.3, col="gray85")
				for (h in 1:length(variants)) # single rate estimated by the "ER" model, i.e. the no-age-structure expectation
					{
						yy = log10(ratesToYears*median(ER_draws[[p]][[h]]))
						lines(c(0.4,length(pair_labels)+0.6), rep(yy,2), lwd=0.6, lty=2, col=variantColours1[h])
					}
				for (i in 1:length(pair_labels))
					{
						for (h in 1:length(variants))
							{
								vS = ratesToYears*rate_draws[[p]][[h]][,i]; xx = i+voc_offsets[h]
								quantiles = log10(quantile(vS, c(0.025,0.25,0.5,0.75,0.975)))
								lines(rep(xx,2), quantiles[c(1,2)], lwd=0.5, col=variantColours1[h])
								lines(rep(xx,2), quantiles[c(4,5)], lwd=0.5, col=variantColours1[h])
								lines(c(xx-stapleWidth,xx+stapleWidth), rep(quantiles[1],2), lwd=0.5, col=variantColours1[h])
								lines(c(xx-stapleWidth,xx+stapleWidth), rep(quantiles[5],2), lwd=0.5, col=variantColours1[h])
								polygon(c(xx-boxWidth,xx+boxWidth,xx+boxWidth,xx-boxWidth), quantiles[c(2,2,4,4)],
										col=variantColours2[h], border=variantColours1[h], lwd=0.5)
								lines(c(xx-boxWidth,xx+boxWidth), rep(quantiles[3],2), lwd=1.2, col=variantColours1[h])
							}
					}
				axis(side=1, cex.axis=0.75, lwd=0, lwd.tick=0.4, tck=-0.015, col="gray30", col.axis="gray30", mgp=c(0,0.55,0),
					 las=2, at=1:length(pair_labels), labels=pair_labels)
				axis(side=2, cex.axis=0.85, lwd=0.4, lwd.tick=0.4, tck=-0.020, col="gray30", col.axis="gray30", mgp=c(1,0.45,0),
					 las=1, at=log10(ats), labels=ats)
				if (p == 1) title(ylab=expression("Transition rate (year"^-1*")"), cex.lab=0.95, mgp=c(2.3,0,0), col.lab="gray30")
				mtext(panel_names[p], side=3, line=0.1, cex=0.8, col="gray30")
				mtext(bquote(bold(.(LETTERS[p]))), side=3, at=0.4, line=0.1, cex=0.9, col="gray30", adj=0)
			}
		dev.off()
	}
rate_draws = list(); ER_draws = list()
for (p in 1:length(panel_constraints))
	{
		c = which(constraints == panel_constraints[p]); rate_draws[[p]] = list(); ER_draws[[p]] = list()
		for (h in 1:length(variants))
			{
				rate_draws[[p]][[h]] = as.matrix(fits_SYM[[h]][[c]]$chains$rates)
				ER_draws[[p]][[h]] = as.matrix(fits_ER[[h]][[c]]$chains$rates)
			}
	}
plotTransitionRates("Figure_6_NEW.pdf", rate_draws, ER_draws)
plotTransitionRates("Figure_S3_NEW.pdf", subsampled_rate_draws, subsampled_ER_draws)

