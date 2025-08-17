%Clear memory
clear
%Number of nuclear image stacks
NucNo = 10;
%Size of voxel in XY plane
voxL = 0.0497184;
%Prepare matrix for storing calculated values
StoreM = zeros(NucNo, 50);

for SampleNo = 1:NucNo
%Create file name such as "nucleus(1).tif", "nucleusmask(1)"
inputname1 = 'nucleus (';
inputname2 = 'nucleusmask (';
nametif = ').tif';
namenumber = sprintf('%d', SampleNo);
%Assemble file names
fname1= [inputname1 namenumber nametif];
fname2= [inputname2 namenumber nametif];
%Obtain information of images
info1 = imfinfo(fname1);
info2 = imfinfo(fname2);

%Number of images in the stack is obrained as "num_images"
num_images1 = numel(info1);
%Read the first TIF image to "Isize"
Isize1 = imread(fname1);
%Obtain pixel sizes in X and Y axis of "Isize"
Nsize1 = size(Isize1);

%Prepare 3D matrix for processing
imagebuffer1 = zeros(Nsize1(1), Nsize1(2), num_images1);
imagebuffer2 = zeros(Nsize1(1), Nsize1(2), num_images1);

%Repeat steps for each XY image
for k = 1:num_images1
    %kth image in the stack is stored in the matrix "imagebuffer1 or 2"
    imagebuffer1(:,:,k) = imread(fname1, k, 'Info', info1);
    imagebuffer2(:,:,k) = imread(fname2, k, 'Info', info2);
end


%%
%Expand z number of the image stacks 2.5 fold
%Voxel size : 0.0497184, 0.0497184, 0.1250000
N = round(num_images1*2.5);
imagebuffer4 = imresize3(imagebuffer1,[Nsize1(1) Nsize1(2) N]);
imagebuffer5 = imresize3(imagebuffer2,[Nsize1(1) Nsize1(2) N]);

%Find the largest object in segmented image
imagebuffer6 = imagebuffer5>0;
imagebuffer6B = bwlabeln(imagebuffer6); %numbering of objects
ObjNo = max(imagebuffer6B,[], 'all'); %find number of objects
ObjSize = zeros(ObjNo,1);
%Search voxel size of each object
for kk=1:ObjNo
    ObjSize(kk) = sum(imagebuffer6B == kk, 'all');
end
%Find the largest object
[~, ObjMax] = max(ObjSize);
imagebuffer6 = imagebuffer6B == ObjMax;

%Calculate volume, surface area, convexhull volume, convexfull ration, long/short axis ratio
s = regionprops3(imagebuffer6,'Volume', "Centroid","PrincipalAxisLength", 'ConvexVolume', 'SurfaceArea');
NucVol = s.Volume*voxL.^3;
NucSurf = s.SurfaceArea*voxL.^2;
SVratio = NucSurf / NucVol;
ConvexVol = s.ConvexVolume*voxL.^3;
ConvexRatio = NucVol / ConvexVol;
LongaxisL = s.PrincipalAxisLength(1)*voxL;
ShortaxisL = s.PrincipalAxisLength(3)*voxL;
Axisratio = ShortaxisL / LongaxisL;

%Save calculated parameters in StoreM matrix (1-7 columns)
StoreM(SampleNo, 1:7) = [NucVol, NucSurf, ConvexVol, ConvexRatio, LongaxisL, ShortaxisL, Axisratio];
%%

%Calculate average intensity, SD, and CV
%Reshape matrix to vector
IntVec1 = reshape(imagebuffer4.*imagebuffer6, 1, []);
%Remove zero elements
IntVec2 = IntVec1==0;
IntVec3 = IntVec1(~IntVec2);
%Calculate mean, SD, CV
IntMean = mean(IntVec3,'all');
IntSD = std(IntVec3, 0, 'all');
IntCV = IntSD/IntMean;
%Store values to StoreM matrix (8-10 columns)
StoreM(SampleNo, 8:10) = [IntMean, IntSD, IntCV];

%Generate negative template of nucleus
imagetemp1 = abs(imagebuffer6-1); %imagebuffer6 is 0 or 1 matrix
imagetemp2 = imagebuffer6; %second template is of positive values

%Prepare cell to store multiple 3D data
NuclMat = cell(20,1);
SegVol = zeros(20,1);
se1 = strel('sphere',5);

%Dilate template successively and generate serial shells
for k = 1:20
    if sum(imagetemp2,'all') > 0
        %Expand the negative template
        imagetemp1 = imdilate(imagetemp1, se1);
        %Isolate overlap of expanded negative temp and positive temp
        NuclMat{k} = imagetemp2.*imagetemp1;
        %Delete overlap from positive temp for next calculation
        imagetemp2 = imagetemp2-NuclMat{k};
        %Calculate serial shell volume and average intensity
        SegVol(k) = sum(NuclMat{k},'all')*voxL.^3;
    end
end
%Identify non-zero elements from SegVol
[~,SegNo] = find(SegVol);
%Find the size of non-zero elements to estimate number of effective shells
[SegSize, ~] = size(SegNo);
%Estimate width of next dilation (1/10 of total shell thickness)
SegWidth = floor(5*SegSize/10);
se1B = strel('sphere',SegWidth);

%Generate negative template of nucleus
imagetemp1 = abs(imagebuffer6-1);
imagetemp2 = imagebuffer6;

%Prepare vectors to store calculated values
SegVol2 = zeros(1, 10);
SegSig = zeros(1, 10);
SegCV = zeros(1, 10);  

%Dilate template successively and generate serial shells
for k = 1:10
    if sum(imagetemp2,'all') > 0
        %Expand the negative template
        imagetemp1 = imdilate(imagetemp1, se1B);
        %Isolate overlap of expanded negative temp and positive temp
        NuclMat{k} = imagetemp2.*imagetemp1;
        %Delete overlap from positive temp for next calculation
        imagetemp2 = imagetemp2-NuclMat{k};
        %Calculate serial shell volume and average intensity
        %Calculation of serial shell volume
        SegVol2(k) = sum(NuclMat{k},'all')*voxL.^3;
        %Calculation of relative intensity of seral shell
        SegSig(k) = sum(NuclMat{k}.*imagebuffer4,'all')/(sum(NuclMat{k},'all')*IntMean);
        %Change shell image to vector
        SegSigReS1 = reshape(NuclMat{k}.*imagebuffer4, [],1);
        %Identify zero elements in the vector
        SegSigRes2 = SegSigReS1 == 0;
        %Isolate non-zero elements
        SegSigRes3 = SegSigReS1(~SegSigRes2);
        %Calcumate standart CV of signal within the shell
        SegCV(k) = std(SegSigRes3, 0, 'all')/mean(SegSigRes3,'all');
    end
end

%Save calculated parameters in StoreM matrix (11-40 columns)
StoreM(SampleNo, 11:20) = SegVol2;
StoreM(SampleNo, 21:30) = SegSig;
StoreM(SampleNo, 31:40) = SegCV;
%%
%Thresholding 4 different image intensities
Hetero = imsegkmeans3(uint16(imagebuffer4),4);
%Store four different intensity range
Int = zeros(4,1);
Int(1) = max((Hetero ==1).*imagebuffer4, [], 'all');
Int(2) = max((Hetero ==2).*imagebuffer4, [], 'all');
Int(3) = max((Hetero ==3).*imagebuffer4, [], 'all');
Int(4) = max((Hetero ==4).*imagebuffer4, [], 'all');
%Reorder intensity thresholds
[Int2,Intorder] = sort(Int);
%Pick up three intensity thresholds from the highest
MaxN1 = Intorder(4);
MaxN2 = Intorder(3);
MaxN3 = Intorder(2);

%Isolate the highest intensity objects
HeteroG4 = Hetero == MaxN1;
se2 = strel('sphere',2);
HeteroG4B = imopen(HeteroG4,se2);

%Select objects with volume larger than 20 voxel
%numbering of each object
HeteroG4C = bwlabeln(HeteroG4B,6);
%Find the number of objects
Nhetero = max(HeteroG4C, [], 'all');
%Prepare storage vector
Ncount = 0;
Heterosize = zeros(Nhetero,1);
%Select objects of >20 voxels and store size of each object
for k = 1:Nhetero
    if sum(HeteroG4C == k, 'all') >20
        %calculate voxel size and store in Heterosize vector
        Ncount = Ncount +1;
        Heterosize(Ncount) = sum(HeteroG4C == k, 'all');       
    end
end
%Find elements with zero size
HeteroMean1 = Heterosize==0;
%Extract non-zero elements
HeteroMean2 = Heterosize(~HeteroMean1);
%Calculate mean, SD, and CV of isolated objects
HeteroMean3 = mean(HeteroMean2)*voxL.^3;
HeteroSD = std(HeteroMean2)*voxL.^3;
HeteroCV = HeteroSD/HeteroMean3;
Ncount

%Save calculated parameters in StoreM matrix (41-44 columns)
StoreM(SampleNo, 41:44) = [Ncount,HeteroMean3, HeteroSD, HeteroCV]; 

%%
%Calculate small and large peaks and their ratio
%Process images with gaussian filter
imagebuffer7A = imgaussfilt3(imagebuffer4, 1.5);
imagebuffer7B = imgaussfilt3(imagebuffer4, 2.5);
%Isolate peak positions from gauss filtered images
Peak1B = imregionalmax(imagebuffer7A, 26);
Peak1C = imregionalmax(imagebuffer7B, 26);
%Count number of peaks
PeakSumB = sum(Peak1B,'all');
PeakSumC = sum(Peak1C,'all');
%Save calculated parameters in StoreM matrix (45-47 columns)
StoreM(SampleNo,45:47) = [PeakSumB, PeakSumC, PeakSumC/PeakSumB];
%%
SampleNo
end

%Load excel files
inputname3 = 'humanantigen_staining';
namexls = '.xls';
fname3= [inputname3 namexls];
%Read table
T1 = readtable(fname3);
%Convert table to matrix
TMat1 = T1{1:NucNo,:};

%Save calculated parameters in StoreM matrix (48-50 columns)
StoreM(:, 48:50) = TMat1;

%Create labes for 64 data points
Label = {'volume1', 'surface', 'convexvolume', 'convexratio', 'longaxis', 'shortaxis', 'axisratio',...
    'intensitymean', 'intensitySD', 'intensityCV', ...
    'segvol1', 'segvaol2', 'segvol3', 'segvol4', 'segvol5', 'segvol6', 'segvol7', 'segvol8', 'segvol9',  'segvol10',...
    'segsig1', 'segsig2', 'segsig3', 'ssegsig4', 'segsig5', 'segsig6', 'segsig7', 'segsig8', 'segsig9', 'segsig10',...
    'segCV1', 'segCV2', 'segCV3', 'segCV4', 'segCV5', 'segCV6', 'segCV7', 'segCV8', 'segCV9', 'segCV10',...
    'heteroNumber', 'heteromean', 'heteroSD', 'heteroCV','small peaks', 'large peaks', 'ratio1', 'volume2', 'total signal', 'ratio2'};
summarytable = array2table(StoreM, 'VariableNames', Label);
%Create file name such as "datamatrix1.tif"
inputname = 'nucleus_data1';
namexls = '.xls';
fname3= [inputname namexls];
%Write Table as excel file
writetable(summarytable, fname3,'Sheet',1);
