%Clear previous data
clear

%Number of different conditions (2 time points X 3 independent
%experiments; 2X3=6)
DataN=6;
%load multiple excel files cotaining;
%Nuclear staining data for H3K9me3 or H3k27me3 'nucleus_data1-'
%Segmented volumes of H3K9me3 or H3k27me3 positive structures 'nucleus_data2-'
inputname1 = 'nucleus_data1-';
inputname2 = 'nucleus_data2-';
excelname1 = '.xls';
excelname2 = '.xlsx';

%%Prepare cell to store input data
%DataCell1 for nuclear staining、DataCell2 for segmentation
DataCell1 = cell(1, DataN*2);
DataCell2 = cell(1, DataN*2);

%Load data from excel files
for k = 1:DataN*2
    namenumber = sprintf('%d', k);
    fname1= [inputname1 namenumber excelname1];
    T1 = readtable(fname1);
    DataCell1{k} = T1{:,1:47};
    fname2= [inputname2 namenumber excelname2];
    DataCell2{k} = readmatrix(fname2); 
end

%%
%For segmentation data, calculate cluster number, cluster mean volume and total cluster volume

DataCell3 = cell(1, DataN*2); %Prepare cell for load calculated values from DataCell2
DataCell4 = cell(1, DataN*2+2); %Prepare cell that contains Datacell1 and Datacell3 side by side
for k = 1:DataN*2
    %Extract kth matrix from DataCell2
    MAT1 = DataCell2{k};
    %If element is empty, put zero
    Ind1 = isnan(MAT1);            
    MAT1(Ind1) = 0; 
    %Convert values to real volume values
    MAT1 = MAT1*0.0497184*0.0497184*0.0497184;
    %Count numbers of clusters
    ChrNo = sum(MAT1>0, 2); 
    [row1,~] = size(MAT1); 
    %Prepare vectors to store mean and SD of cluster volumes
    ChrVol = zeros(row1,1);  
    ChrSD = zeros(row1,1);
    %For each row, calculate mean and SD of cluster volumes
    for m = 1:row1
        ChrVol(m) = mean(nonzeros(MAT1(m,:)));
        ChrSD(m) = std(nonzeros(MAT1(m,:)));
    end
    %Calculate the total cluster volume
    ChrSum = ChrNo.*ChrVol;
    %Make Matrix containing number, mean volume, total volume, and SD
    MAT1B =  [ChrNo ChrVol ChrSum ChrSD];
    %Replace elements with na to zero
    Ind2 = isnan(MAT1B);  
    MAT1B(Ind2) = 0; 
    %Input calculated MAT1B to cell
    DataCell3{k} = MAT1B;
    %Combine nuclear staining data with segmentation data
    DataCell4{k} = [DataCell1{k} DataCell3{k}];
    
end
%At the end of DataCell4, add two more matrices that are sum of either odd
%or even-numbered cell elements (corresponding to control and Rett)
DataCell4{DataN*2+1} = DataCell4{1}; %control group 7day (1,2,3 trials) 21 day (1, 2, 3 trials)
DataCell4{DataN*2+2} = DataCell4{2}; %Rett group 7day (1,2,3 trials) 21 day (1, 2, 3 trials)
for k = 2:DataN
    DataCell4{DataN*2+1} = vertcat(DataCell4{DataN*2+1}, DataCell4{k*2-1});
    DataCell4{DataN*2+2} = vertcat(DataCell4{DataN*2+2}, DataCell4{k*2});
end

%Prepare table labels combining the labels from excel file and new labels
Tablelabel1 = [T1.Properties.VariableNames];
Tablelabel2 = {'ChrNo', 'ChrVol', 'ChrSum', 'ChrSD'};
Tablelabel = [Tablelabel1{1:47} Tablelabel2];

%Prepare cells that combines specific conditions
DataCell5 = cell(1, 4);
DataCell5{1} = vertcat(DataCell4{1}, DataCell4{3}, DataCell4{5}); %7days after transplant control cell
DataCell5{2} = vertcat(DataCell4{2}, DataCell4{4}, DataCell4{6}); %7days after transplant Rett cell
DataCell5{3} = vertcat(DataCell4{7}, DataCell4{9}, DataCell4{11}); %21days after transplant control cell
DataCell5{4} = vertcat(DataCell4{8}, DataCell4{10}, DataCell4{12}); %21days after transplant Rett cell
DataCell5{5} = DataCell4{DataN*2+1}; %7 and 21days after transplant control cell
DataCell5{6} = DataCell4{DataN*2+2}; %7 and 21days after transplant Rett cell
%%
%Make box-and-whisker plot

%Make vector to specify parameters
Ind = [1 2 4 7 8 10 45 46 48 50 51];

%Mann-Whitney U test for 11 selected parameters
Psignrank = zeros(3,11); %Probabiity P
Hsignrank = zeros(3,11); %Judgement H
for i = 1:3
    PlotMat1 = DataCell5{2*i-1};
    PlotMat2 = DataCell5{2*i};
    %If Hsignrank is 1, difference is significant
    for j = 1:11
        [Psignrank(i,j),Hsignrank(i,j) ] = ranksum(PlotMat1(:,Ind(j)),PlotMat2(:,Ind(j)));
    end
end

%Three panels are made, 7days, 21days, 7plus21days for 11 parameters
%Figure 1, 2, 3
for i = 1:3
    figure
    for j = 1:11
        PlotMat1 = DataCell5{2*i-1};
        PlotMat2 = DataCell5{2*i};
        PM = [PlotMat1(:,Ind(j));PlotMat2(:,Ind(j))];
        [N1, ~] = size(PlotMat1(:,Ind(j)));
        [N2, ~] = size(PlotMat2(:,Ind(j)));
        g1 = repmat({'Cont'},N1,1);
        g2 = repmat({'Rett'},N2,1);
        Grp = [g1;g2];
        subplot(3, 4, j)
        boxplot(PM, Grp,'Notch','on')
        title(Tablelabel{j})
    end
end
%%

%Calculate PCA coefficients for combined matrix in DataCell4
%Order of RefMAT is 1,3,5,7,9,11,2,4,6,8,10,12 
%1,3,5,7,9,11 = control 2,4,6,8,10,12 = Rett
%1~6 day 7, 7~12 day 21
RefMAT = vertcat(DataCell4{DataN*2+1}, DataCell4{DataN*2+2});

%Calculate variance for each column
TMatW = 1./var(RefMAT);
%After normalization by variance, PCA is applied
[wcoeff,score,latent,tsquared,explained] = pca(RefMAT,'VariableWeights',TMatW);

%Calculate mean for each parameter
TMatMean = mean(RefMAT);
%Make orthonormal coefficient matrix for data projection
coefforth = (diag(std(RefMAT)))\wcoeff;

%Calculate matrix projected to PCA space for 7days after transplatation of
%control cells
%Calculate total sample size
[row2,~] = size(DataCell5{1});
%Replicate mean value in row direction
RepMean1 = repmat(TMatMean, row2, 1);
%Replicate variance value in row direction
RepVar1 = repmat(TMatW, row2, 1);
%Project data to PCA space using coefficient matrix
cscores1 = ((DataCell5{1}-RepMean1).*sqrt(RepVar1))*coefforth;

%Calculate matrix projected to PCA space for 7days after transplatation of
%Rett cells
%Calculate total sample size
[row3,~] = size(DataCell5{2});
%Replicate mean value in row direction
RepMean2 = repmat(TMatMean, row3, 1);
%Replicate variance value in row direction
RepVar2 = repmat(TMatW, row3, 1);
%Project data to PCA space using coefficient matrix
cscores2 = ((DataCell5{2}-RepMean2).*sqrt(RepVar2))*coefforth;

%Calculate matrix projected to PCA space for 21days after transplatation of
%control cells
%Calculate total sample size
[row4,~] = size(DataCell5{3});
%Replicate mean value in row direction
RepMean3 = repmat(TMatMean, row4, 1);
%Replicate variance value in row direction
RepVar3 = repmat(TMatW, row4, 1);
%Project data to PCA space using coefficient matrix
cscores3 = ((DataCell5{3}-RepMean3).*sqrt(RepVar3))*coefforth;

%Calculate matrix projected to PCA space for 21days after transplatation of
%Rett cells
%Calculate total sample size
[row5,~] = size(DataCell5{4});
%Replicate mean value in row direction
RepMean4 = repmat(TMatMean, row5, 1);
%Replicate variance value in row direction
RepVar4 = repmat(TMatW, row5, 1);
%Project data to PCA space using coefficient matrix
cscores4 = ((DataCell5{4}-RepMean4).*sqrt(RepVar4))*coefforth;
%%
%Plot variance value explained by each PCA component
%Figure 4
figure()
pareto(explained)
xlabel('Principal Component')
ylabel('Variance Explained (%)')

%Plot contribution of each variable
%Figure 5
figure()
biplot(coefforth(:,1:2),'Scores',score(:,1:2),'Varlabels',Tablelabel);

%%

%Show PC1 and PC2 of PCA for control and Rett cells 7days after transplantation
%Figure 6
figure()
scatter(cscores1(:,1), cscores1(:,2), 9,'o','filled', 'MarkerEdgeColor','[0 0.4470 0.7410]','MarkerFaceColor','[0 0.4470 0.7410]')
hold on
scatter(cscores2(:,1), cscores2(:,2), 9,'o','filled','MarkerEdgeColor', '[0.8500 0.3250 0.0980]','MarkerFaceColor','[0.8500 0.3250 0.0980]')
legend('7d cont','7d rett','Location','southwest')
xlim([-15 +15])
ylim([-15 +15])

%Show PC1 and PC2 of PCA for control and Rett cells 21days after transplantation
%Figure 7
figure()
scatter(cscores3(:,1), cscores3(:,2), 9,'o','filled', 'MarkerEdgeColor', '[0.4940 0.1840 0.5560]','MarkerFaceColor','[0.4940 0.1840 0.5560]')
hold on
scatter(cscores4(:,1), cscores4(:,2), 9,'o','filled','MarkerEdgeColor', '[0.9290 0.6940 0.1250]','MarkerFaceColor','[0.9290 0.6940 0.1250]')
legend('21d cont','21d rett','Location','southwest')
xlim([-15 +15])
ylim([-15 +15])

%Show PC1 and PC2 of PCA for 7 and 21days after transplantation for control
%cells
%Figure 8
figure()
scatter(cscores1(:,1), cscores1(:,2), 9,'o','filled', 'MarkerEdgeColor','[0 0.4470 0.7410]','MarkerFaceColor','[0 0.4470 0.7410]')
hold on
scatter(cscores3(:,1), cscores3(:,2), 9,'o','filled', 'MarkerEdgeColor','[0.4940 0.1840 0.5560]','MarkerFaceColor','[0.4940 0.1840 0.5560]')
legend('7d cont','21d cont','Location','southwest')
xlim([-15 +15])
ylim([-15 +15])

%Show PC1 and PC2 of PCA for 7 and 21days after transplantation for Rett
%cells
%Figure 9
figure()
scatter(cscores2(:,1), cscores2(:,2), 9,'o','filled','MarkerEdgeColor', '[0.8500 0.3250 0.0980]','MarkerFaceColor','[0.8500 0.3250 0.0980]')
hold on
scatter(cscores4(:,1), cscores4(:,2), 9,'o','filled','MarkerEdgeColor', '[0.9290 0.6940 0.1250]','MarkerFaceColor','[0.9290 0.6940 0.1250]')
legend('7d rettt','21d rett','Location','southwest')
xlim([-15 +15])
ylim([-15 +15])


%Show PC1 and PC2 of PCA for (control vs Rett) X (7days vs 21dayss)
%Figure 10
figure()
scatter(cscores1(:,1), cscores1(:,2), 9,'o','filled', 'MarkerEdgeColor','[0 0.4470 0.7410]','MarkerFaceColor','[0 0.4470 0.7410]')
hold on
scatter(cscores2(:,1), cscores2(:,2), 9,'o','filled','MarkerEdgeColor', '[0.8500 0.3250 0.0980]','MarkerFaceColor','[0.8500 0.3250 0.0980]')
scatter(cscores3(:,1), cscores3(:,2), 9,'o','filled', 'MarkerEdgeColor', '[0.4940 0.1840 0.5560]','MarkerFaceColor','[0.4940 0.1840 0.5560]')
scatter(cscores4(:,1), cscores4(:,2), 9,'o','filled','MarkerEdgeColor', '[0.9290 0.6940 0.1250]','MarkerFaceColor','[0.9290 0.6940 0.1250]')
legend('7d cont','7d rett','21d cont','21d rett','Location','southwest')
xlim([-15 +15])
ylim([-15 +15])


%%
%Clustering analysis by tSNE
%Calculate sample numbers
[row6, ~] = size(DataCell5{1}); %7days after transplantation control cell
[row7, ~] = size(DataCell5{3}); %21days after transplantation control cell
[row8, ~] = size(DataCell5{2}); %7days after transplantation Rett cell
[row9, ~] = size(DataCell5{4}); %21days after transplantation Rett cell
%Make matrix to label each column
group = [zeros(row6,1); ones(row7, 1); ones(row8, 1)*2; ones(row9, 1)*3];
%tSNE calculation
%RefMAT order is 1,3,5,7,9,11,2,4,6,8,10,12 
%1,3,5,7,9,11 = control 2,4,6,8,10,12 = Rett
%1~6 day 7, 7~12 day 21
Y = tsne(RefMAT,'Algorithm','exact','Distance','spearman', 'NumPCAComponents', 15,'Perplexity',100,'Exaggeration',20);

%%
%Show clusters (control vs Rett) X (7days vs 21days)
%Figure 11
figure ()
gscatter(Y(:,1),Y(:,2),group,'bgym','.',12)
legend('7d cont','21d cont','7d rett','21d rett','Location','northwest')

%Show clusters　(control vs Rett)
%Figure 12
figure ()
gscatter(Y(:,1),Y(:,2),group,'kkrr','.',12)
legend('cont','rett','Location','northwest')

%Show clusters　(7days vs 21days)
%Figure 13
figure ()
gscatter(Y(:,1),Y(:,2),group,'byby','.',12)
legend('7d','21d','Location','northwest')

%%
%Find optimal number of clusters using silhouette plot
%Prepare vecto and cell for storing
cluster = zeros(1,5);
idxCell = cell(5);
%Test cluster size from 4 to 8
%Figure 14-18
for i = 4:8
    %k-means法によりクラスターを3-7つに分類
    cell{i-3} = kmeans(Y,i);
    %Show silhouette plot
    figure
    [silh3,h] = silhouette(Y,cell{i-3},'cityblock');
    xlabel('Silhouette Value')
    ylabel('Cluster')
    cluster(i-3) = mean(silh3);
end
%Show silhouette values for different cluster sizes (4-8)
%Figure 19
figure
bar(cluster)
%Identify the best fit cluster
[MaxV,MaxInd] = max(cluster);
%Put the best fit clustering to idx vector
idx = cell{MaxInd};
%Plot best classified clusters
%Figure 20
figure;
plot(Y(idx==1,1),Y(idx==1,2),'r.','MarkerSize',12)
hold on
plot(Y(idx==2,1),Y(idx==2,2),'g.','MarkerSize',12)
plot(Y(idx==3,1),Y(idx==3,2),'b.','MarkerSize',12)
plot(Y(idx==4,1),Y(idx==4,2),'c.','MarkerSize',12)
plot(Y(idx==5,1),Y(idx==5,2),'m.','MarkerSize',12)
plot(Y(idx==6,1),Y(idx==6,2),'y.','MarkerSize',12)
if MaxInd >3
plot(Y(idx==7,1),Y(idx==7,2),'r.','MarkerSize',8,'Marker',"*")
end
if MaxInd >4
plot(Y(idx==8,1),Y(idx==8,2),'g.','MarkerSize',8,'Marker',"+")
end 
legend('group1','group2','group3','group4','group5','group6','group7','group8','Location','northwest')


%%
%Put numbering of clusters divided into four different conditions
%four different conditions（P7 control, P21 control, P7 Rett, P21 control）
Vidx = cell(1,4);
Vidx{1}= idx(1:row6);
Vidx{2}= idx(row6+1:row6+row7);
Vidx{3} = idx(row6+row7+1:row6+row7+row8);
Vidx{4} = idx(row6+row7+row8+1:row6+row7+row8+row9);
%Optimal cluster number
ClustNo = MaxInd+3;
%特定のクラスターかつ細胞種に属する核がいくつあるか計算
%Calculate cell numbers belong to specific clusters and conditions
gNo = zeros(4,ClustNo);
for i = 1:ClustNo
    for j = 1:4
        gNo(j, i) = sum(Vidx{j}==i);
    end
end
%Normalize cell numbers, which are different between four conditions
mgNo = zeros(4,ClustNo);
for i = 1:4
    mgNo(i,:)=gNo(i,:)*length(idx)/(4*length(Vidx{i}));
end

%For 5 clusters, calculate relative amount of 4 conditions
idxvec = zeros(ClustNo,4);
for i = 1:ClustNo
    for j = 1:4
        idxvec(i,j) = mgNo(j,i)/sum(mgNo(:,i));
    end
end

%Show bar graph for the ratio of 4 conditions in each cluster
%Figure 21
figure
bar(idxvec)
legend('7d cont','21d cont','7d rett','21d rett','Location','northeast')
ylim([0 0.7])
%%
Order = cell(1, ClustNo);
Average = zeros(1, ClustNo);
for i = 1:ClustNo
    Order{i} = find(idx==i);
    Average(i) = mean(RefMAT(Order{i},46));

end
%%
%save('myWorkspace.mat')
%%
%figHandles = findall(groot, 'Type', 'figure');
%figHandles = findobj('Type', 'figure');
%for i = 1:length(figHandles)
    %savefig(figHandles(i), sprintf('Figure%d.fig', i));
%end
