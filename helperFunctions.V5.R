library(RColorBrewer)
library(lme4)
library(multcomp)
library(modelbased)

color.list <- c(brewer.pal(12, "Paired"),brewer.pal(12, "Set3"),brewer.pal(8, "Pastel2"),colorRampPalette(c("grey20","grey70"))(4))
to <- color.list[22]
ss <- color.list[18]
color.list[22] <- ss
color.list[18] <- to

color.gradient <- function(x, colors=c("blue","yellow","red"), colsteps=50, dscale=NULL) {
  if (!is.null(dscale)) {
    x[which(x < dscale[1])] <- dscale[1]
    x[which(x > dscale[2])] <- dscale[2]
  }
  return( colorRampPalette(colors) (colsteps) [ findInterval(x, seq(min(x,na.rm = T),max(x,na.rm = T), length.out=colsteps)) ] )
}

grad.legend <- function (x,y,colors = c("blue","yellow","red"),colsteps = 50) {
  for (cg in seq(0,100)) {
    lines(c(x[1],x[2])
          ,c(y[1]+cg*abs(y[2]-y[1])/100,y[1]+cg*abs(y[2]-y[1])/100)
          ,col=color.gradient(seq(0,100),colors = colors,colsteps = colsteps)[cg]
    )
    text(x[2]*1.01,y[2],labels = "Max",adj = 0)
    text(x[2]*1.01,y[1],labels = "Min",adj = 0)
  }
}

anyOverlap <- function (data, category.column, element.column, description.column, sort = T, ptype = "min") {
  if (sort) {
    catIds <- names(sort(table(data[,category.column]),decreasing = T))  
  } else {
    catIds <- names(table(data[,category.column]))
  }
  
  if (length(catIds) <= 1) return(NULL)
  ov <- data.frame(descriptionOne=c(),categoryOne=c(),elementOne=c(),overlap=c(),elementTwo=c(),descriptionTwo=c(),categoryTwo=c(),commonElements=c(),stringsAsFactors = F)
  om <- matrix(data=0
               ,nrow = length(catIds)
               ,ncol = length(catIds)
               ,dimnames = list("rows"=mixedsort(as.character(catIds)),"cols"=mixedsort(as.character(catIds)))
  )
  for (i in 1:length(catIds)) {
    # message(catIds[i])
    descriptionOne <- data[which(data[,category.column] == catIds[i])[1],description.column]
    elementOne <- data[which(data[,category.column] == catIds[i]),element.column]
    
    if (i+1 <= length(catIds)) {
      for (b in (i+1):length(catIds)) {
        
        descriptionTwo <- data[which(data[,category.column] == catIds[b])[1],description.column]
        elementTwo <- data[which(data[,category.column] == catIds[b]),element.column]
        
        elementIntersect <- intersect(elementOne,elementTwo)
        intersectList <- gsub(" ","",paste(elementIntersect,sep="",collapse=","))
        
        ov <- rbind(ov,data.frame(descriptionOne,catIds[i],length(elementOne),length(elementIntersect),length(elementTwo),descriptionTwo,catIds[b],intersectList))
        if (ptype == "min") {
          om[as.character(catIds[i]),as.character(catIds[b])] <- round(length(elementIntersect)*100/min(c(length(elementOne),length(elementTwo))))  
        } else if (ptype == 1) {
          om[as.character(catIds[i]),as.character(catIds[b])] <- round(length(elementIntersect)*100/length(elementOne))  
        } else if (ptype == 2) {
          om[as.character(catIds[i]),as.character(catIds[b])] <- round(length(elementIntersect)*100/length(elementTwo))  
        } else if (ptype == "max") {
          om[as.character(catIds[i]),as.character(catIds[b])] <- round(length(elementIntersect)*100/max(c(length(elementOne),length(elementTwo))))  
        }
        
        om[as.character(catIds[i]),as.character(catIds[i])] <- 100
        om[as.character(catIds[b]),as.character(catIds[b])] <- 100
      }
    }
  }
  colnames(ov) <- c("descriptionOne","categoryOne","elementOne","overlap","elementTwo","descriptionTwo","categoryTwo","commonElements")
  return(list(otable=ov,omatrix=om))
}

label_clusters <- function (coord=NULL,clusters=NULL,radius = 1, cex = 0.7) {
  c <- cbind(
    x=aggregate(coord[,1],by=list(clusters),FUN=median)$x
    ,y=aggregate(coord[,2],by=list(clusters),FUN=median)$x
  )
  if (radius) {
    symbols(c
            ,circles=rep(radius,nrow(c))
            ,inches = F
            ,bg = color.list[seq(nrow(c))]
            # ,fg = color.list[seq(nrow(c))]
            ,add=T)  
  }
  
  text(c
       ,labels = levels(factor(clusters))
       ,cex=cex)
}

scMCA <- function(scdata, mcadata, numbers_plot=3, shiny_ui = T){
  tst.expr <- data.frame(matrix(nrow = dim(mcadata)[1],ncol=dim(scdata)[2]))
  rownames(tst.expr)<-rownames(mcadata)
  colnames(tst.expr)<-colnames(scdata)
  for (i in rownames(tst.expr)) {
    if(i%in%rownames(scdata))tst.expr[i,]<- scdata[i,]
  }
  tst.expr[is.na(tst.expr)]<-0
  tst.expr<-as.matrix(t(t(tst.expr)/colSums(tst.expr))*100000)
  tst.expr<-log(tst.expr+1)
  cors <- cor(log(mcadata+1),tst.expr)
  
  cors_index <- apply(cors,2,gettissue,numbers_plot)
  cors_index <- sort(unique(as.integer(cors_index)))
  scblast.result <- apply(cors,2,function(x) rownames(cors)[which.max(x)])
  cors_in = cors[cors_index,]
  colnames(cors_in)<-colnames(scdata)
  cors_out = reshape2::melt(cors_in)[c(2,1,3)]
  colnames(cors_out)<- c("Cell","Cell type","Score")
  cors_out <- as.data.frame(cors_out %>% group_by(Cell) %>% top_n(n=numbers_plot,wt=Score))
  
  
  result <- list()
  result[["cors_matrix"]] <- cors
  result[['top_cors']]<-numbers_plot
  result[['scMCA']]<-scblast.result
  result[['scMCA_probility']]<-cors_out
  return(result)
}

gettissue <- function(x,Num=3){
  top_markers <-order(x,decreasing = T)[1:Num]
  return(top_markers)
}

differential_abundance_wrapper <- function(counts, md, formula, K){
  ## Fit the GLMM for each cluster separately
  ntot <- colSums(counts)
  fit_binomial <- lapply(1:nrow(counts), function(i){
    
    data_tmp <- data.frame(y = as.numeric(counts[i, rownames(md)]),
                           total = ntot[rownames(md)], md)
    
    fit_tmp <- glmer(formula, weights = total, family = binomial,
                     data = data_tmp)
    
    ## Fit contrasts one by one
    out <- apply(K, 1, function(k){
      contr_tmp <- glht(fit_tmp, linfct = matrix(k, 1))
      summ_tmp <- summary(contr_tmp)
      pval <- summ_tmp$test$pvalues
      return(pval)
    })
    return(out)
  })
  pvals <- do.call(rbind, fit_binomial)
  colnames(pvals) <- paste0("pval_", rownames(K))
  rownames(pvals) <- rownames(counts)
  ## Adjust the p-values
  adjp <- apply(pvals, 2, p.adjust, method = "BH")
  colnames(adjp) <- paste0("adjp_", rownames(K))
  return(list(pvals = pvals, adjp = adjp))
}

FetchSCEData <- function (object=NULL, data=NULL, features=NULL) {
  
  if (is.null(object) | !is(object, "SummarizedExperiment")) {
    stop("This object is not a SummarizedExperiment object")
  }
  
  if (is.null(data) | !data %in% assayNames(object)) {
    stop(paste("Assay",data,"is not defined in this Experiment"))
  }
  if (is.null(features)) {
    stop("features to fetch not defined")
  }
  allf <- rownames(assay(object,data))
  if (any(!features %in% allf)) {
    stop("some features not found in the assay")
  }
  
  mr <- assay(object, data)[features,]
  snames <- NULL
  # snames <- ifelse(length(features) > 1,colnames(mr),names(mr))
  if(length(features) > 1) {
    snames <- colnames(mr)
  } else {
    snames <- names(mr)
  }
  if (is.null(length(snames)) | !length(snames)) {
    stop("could not find any sample in this assay")
  }
  mr <- matrix(mr
               , nrow = length(features)
               , ncol = length(snames)
               , dimnames = list(rownames=features
                                 ,colnames=snames
               )
  )
  return(mr)
}

FetchGeneNames <- function(object=NULL) {
  if (class(object) == "SingleCellExperiment") {
    allGenesInObject <- rownames(object)
  } else if (class(object) == "Seurat") {
    allGenesInObject <- rownames(object@data)
  } else {
    allGenesInObject <- rownames(object)
  }
  return(allGenesInObject)
}

FetchNormCounts <- function(object=NULL) {
  if (class(object) == "SingleCellExperiment") {
    return(assay(object,"normcounts"))
  } else if (class(object) == "Seurat") {
    return(object@data)
  } else {
    return(object)
  }
}

FetchCellNames <- function(object=NULL) {
  if (class(object) == "SingleCellExperiment") {
    return(colnames(sce))
  } else if (class(object) == "Seurat") {
    return(object@cell.names)
  } else {
    return(colnames(object))
  }
}

GeneSetScore <- function (object,genes.list = NULL, genes.pool = NULL, n.bin = 25, 
                          seed.use = 1, ctrl.size = 100, enrich.name = "Cluster", 
                          random.seed = 1) 
{
  set.seed(seed = random.seed)
  # genes.old <- genes.list
  
  if (is.null(x = genes.list)) {
    stop("Missing input gene list")
  }
  
  allGenesInObject <- FetchGeneNames(object) # Either SingleCellExperiment, Seurat or matrix
  
  genes.list <- lapply(X = genes.list, FUN = function(x) {
    return(intersect(x = x, y = allGenesInObject))
  })
  
  cluster.length <- length(x = genes.list)
  
  if (is.null(x = genes.pool)) {
    genes.pool = allGenesInObject
  }
  
  # Get gene expression average
  data.avg <- Matrix::rowMeans(x = FetchNormCounts(object)[genes.pool,])
  
  # Divide expression average into 25 quantiles
  data.avg <- data.avg[order(data.avg)]
  data.cut <- as.numeric(x = Hmisc::cut2(x = data.avg, m = round(x = length(x = data.avg)/n.bin)))
  names(x = data.cut) <- names(x = data.avg)
  tb.ctrl <- table(data.cut)
  
  # Sample ctrl.size (100) genes from each quantile where every gene in gene.list is represented.
  ctrl.use <- vector(mode = "list", length = cluster.length)
  for (i in 1:cluster.length) {
    tb <- table(data.cut[genes.list[[i]]])
    for (b in names(tb)) {
      ctrl.use[[i]] <- c(ctrl.use[[i]], names(x = sample(x = data.cut[which(x = data.cut == b)]
                                                         , size = min(ctrl.size*tb[b],tb.ctrl[b])
                                                         , replace = FALSE)
      )
      )
    }
  }
  
  # remove duplicates. This I do not understand very well.
  ctrl.use <- lapply(X = ctrl.use, FUN = unique)
  
  # Mean of ctrl genes at each cell for each gene set
  ctrl.scores <- matrix(data = numeric(length = 1L), nrow = length(x = ctrl.use), 
                        ncol = length(FetchCellNames(object)))
  for (i in 1:length(ctrl.use)) {
    genes.use <- ctrl.use[[i]]
    ctrl.scores[i, ] <- Matrix::colMeans(x = FetchNormCounts(object)[genes.use, ])
  }
  
  # Mean of gene set at each cell
  genes.scores <- matrix(data = numeric(length = 1L), nrow = cluster.length, 
                         ncol = length(FetchCellNames(object)))
  for (i in 1:cluster.length) {
    genes.use <- genes.list[[i]]
    genes.scores[i, ] <- Matrix::colMeans(x = FetchNormCounts(object)[genes.use, , drop = FALSE])
  }
  
  genes.scores.use <- genes.scores - ctrl.scores
  rownames(x = genes.scores.use) <- names(genes.list)
  genes.scores.use <- as.data.frame(x = t(x = genes.scores.use))
  rownames(x = genes.scores.use) <- FetchCellNames(object)
  gc(verbose = FALSE)
  return(genes.scores.use)
}

colMeans_drop0 <- function (dgCMat, ...) {
  nnz_per_col <- diff(dgCMat@p)
  nnz_per_col[nnz_per_col == 0] <- 1  ## just avoid doing 0 / 0
  setNames(Matrix::colSums(dgCMat, ... ) / nnz_per_col, 1:ncol(dgCMat))
}

plotQCData <- function (seuratObject,reduction,vars, title, dimnames, ncol=3) {
  em <- Embeddings(seuratObject,reduction = reduction)[,1:2]
  if(!is.null(dimnames)) {
    colnames(em) <- dimnames
  }
  df <- FetchData(seuratObject,vars = vars)
  df <- cbind(em,df)
  
  dotSize <- 0.2
  xSize <- 8
  titleSize <- 12
  
  plotList <- list()
  for (f in vars) {
    plotList[[f]] <- ggplot(df,aes_string(x=colnames(em)[1],y=colnames(em)[2])) +
      geom_point(aes_string(color = f), size = dotSize) +
      ggtitle(f) +
      theme(panel.grid = element_blank()
            ,panel.background = element_blank()
            , legend.position = "none"
            , axis.title = element_text(size = xSize)
            , title = element_text(size = titleSize)
      )
    if (is.numeric(df[,f])) {
      plotList[[f]] <- plotList[[f]] +
        scale_color_gradientn(colors = colorRampPalette(colors = c("blue","yellow","red"))(3))
    } else {
      plotList[[f]] <- plotList[[f]] +
        scale_color_manual(values = c(color.list,color.list))
    }
  }
  
  do.call("grid.arrange", c(plotList, ncol=ncol,top=title))
  #textGrob(title,gp=gpar(fontsize=20,font=3))
}

analyseSingleCell <- function (counts,
                               useAssay,
                               regressFactors,
                               pcas,
                               rs = c(0.5),
                               seed,
                               perpl,
                               filterGenes,
                               minGenes,
                               minCells,
                               selectCells,
                               cellsMetadata,
                               SGeneNames,
                               G2MGeneNames,
                               nvar,
                               impute = F,
                               verbose = T) {
  
  this.s.genes <- rownames(counts)[rownames(counts) %in% SGeneNames]
  this.g2m.genes <- rownames(counts)[rownames(counts) %in% G2MGeneNames]
  
  if (verbose) {message("Create Object")}
  if (is.null(selectCells)) {selectCells <- colnames(counts)}
  dummySC <- CreateSeuratObject(counts[!rownames(counts) %in% filterGenes,selectCells]
                                ,project = "Mouse Embryo Hearts from MibKO"
                                ,assay = "RNA"
                                ,min.cells = minCells
                                ,min.features = minGenes
                                ,names.field = c(1,2)
                                ,names.delim = "_")
  dummySC <- AddMetaData(dummySC,
                         metadata = as.data.frame(cellsMetadata[colnames(dummySC),]))
  if (verbose) {message("Normalize Data")}
  dummySC <- NormalizeData(dummySC,
                           normalization.method = "LogNormalize",
                           scale.factor = 10000)
  if (verbose) {message("Score Cell Cycle")}
  dummySC <- CellCycleScoring(dummySC,
                              s.features = this.s.genes[this.s.genes %in% rownames(dummySC)],
                              g2m.features = this.g2m.genes[this.g2m.genes %in% rownames(dummySC)],
                              set.ident = F)
  dummySC <- AddMetaData(dummySC,
                         metadata = dummySC$S.Score - dummySC$G2M.Score,
                         col.name = 'CC.Difference')
  if (verbose) {message("SC Transform")}
  dummySC <- SCTransform(dummySC,
                         vars.to.regress = regressFactors,
                         variable.features.n = nvar,
                         verbose = FALSE)
  if (verbose) {message("PCA")}
  dummySC <- RunPCA(dummySC,
                    assay = useAssay,
                    reduction.key = "PC_",
                    features = VariableFeatures(object = dummySC,
                                                assay = useAssay)
  )
  if (verbose) {message("Find Clusters")}
  dummySC <- FindNeighbors(dummySC,
                           dims = pcas,
                           assay = useAssay,
                           reduction = "pca")
  for (res in rs) {
    dummySC <- FindClusters(dummySC,
                            resolution = res,
                            verbose = F)  
  }
  if (verbose) {message("Create tSNE")}
  dummySC <- RunTSNE(dummySC,
                     assay = useAssay,
                     seed.use = seed,
                     dims = pcas,
                     perplexity = perpl,
                     reduction.name = paste0("tSNE.",perpl),
                     reduction.key = paste0("tSNE",perpl,"_")
  )
  
  if (impute) {
    if (verbose) {message("Impute Expression")}
    set.seed(seed = seed)
    dummySC <- RunALRA(dummySC,
                       assay = useAssay,
                       slot = "data",
                       setDefaultAssay = F
    )
  }
  if (verbose) {message("UMAP Reduction")}
  dummySC <- RunUMAP(dummySC,
                         assay = useAssay,
                         seed.use = seed,
                         dims = pcas,
                         verbose = verbose
  )
  
  if (verbose) {message("Annotate Cells")}
  bpen <- BlueprintEncodeData()
  singler <- list()
  singler[["bpen"]] <- SingleR(method = "cluster"
                               , test = Seurat::Assays(dummySC,slot = useAssay)@data
                               , ref = bpen
                               , labels = bpen$label.main
                               , clusters = Idents(dummySC)
                               , genes = "de"
                               , quantile = 0.8
                               , fine.tune = T
                               , tune.thresh = 0.05
                               , sd.thresh = 1)
  
  for (c in levels(Idents(dummySC))) {
    dummySC@meta.data$bpenFTLabels[Idents(dummySC) == as.character(c)] <- singler$bpen[as.character(c),"labels"]
  }
  return(dummySC)
}

library(sp)
selectCells <- function (df, x = 1, y = 2, cols = 4) {
  plot.new()
  plot(df[,x],df[,y],col=color.list[factor(df[,cols])], pch=19)
  coords <- locator(type="l")
  res <- point.in.polygon(df[,x], df[,y], coords$x, coords$y)
  plot(df[,x],df[,y],col=color.list[factor(res)], pch=19)
  return(as.logical(res))
}

anyOverlapNew <- function (data, category.column, element.column, sep = ", ") {
  data <- as.data.frame(data,stringAsFactors=F)
  cats <- data[,category.column]
  data <- apply(data,1,function (x){
    g <- strsplit(x[element.column],sep,fixed = T)[[1]]
    return(g)
  })
  names(data) <- cats
  nms <- combn( names(data) , 2 , FUN = paste0 , collapse = "." , simplify = FALSE )
  eo <- combn( data, 2 , simplify = FALSE )
  names(eo) <- nms
  eo <- lapply(eo,function(l) {Reduce(intersect, l)})
  no <- crossprod(table(stack(data)))
  return(list(elementsPerCategory=data,elementOverlaps=eo,numberOverlaps=no))
}

range01 <- function(x){(x-min(x))/(max(x)-min(x))}

minD <- function (x) {
  d <- diag(x)
  nc <- permutations(dim(x)[1],2,seq(dim(x)[1]),repeats.allowed=T)
  mn <- apply(nc,1,function (y) {min(d[y[1]],d[y[2]])})
  x <- x/mn
  return(x)
}

### V5
second_d <- function (x) {
  df <- data.frame(y=cumsum((unlist(table(x)))),x=as.numeric(names(table(x))))
  df <- smoothing(df, method = "loess",strength = 0.3)
  xprime <- df$x[-1] - diff(df$x)/2
  dydx <- diff(df$y)/diff(df$x)
  sdydx <- smoothing(dydx, method = "loess")
  xpprime <- xprime[-1] - diff(xprime)/2
  d2ydx2 <- diff(sdydx)/diff(xprime)
  sd2ydx2 <- smoothing(d2ydx2, method = "loess")
  return(data.frame(y=d2ydx2,sy=sd2ydx2,x=xpprime))
}