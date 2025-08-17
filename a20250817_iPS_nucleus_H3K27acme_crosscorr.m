%Clear memory
clear
%Change directory
cd 'G:\マイドライブ\MATLAB sync\iPS Transplant paper\20250811 MECP2 Figure 5 correlation'
%Number of nuclear image stacks
NucNo = 1384;
%Size of voxel in XY plane
voxL = 0.0497184;
%Prepare matrix for storing calculated values-
StoreM = zeros(NucNo,3);  
CoMat = zeros(NucNo,1);
%%
for SampleNo = 1:NucNo

%Create file names 
inputname1 = 'H3K27me3(';
inputname2 = 'H3K27ac(';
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
    imagebuffer1(:,:,k) = imread(fname1, k, 'Info', info1); %H3K27me3
    imagebuffer2(:,:,k) = imread(fname2, k, 'Info', info2); %H3K27ac
    
end
%%
%Calculate cross correlation
H3me = imagebuffer1;
H3ac = imagebuffer2;
%Count non-zero voxels in H3K27me3
Sumpositive = sum(H3me>0,"all");
%Calculate total number of voxels
TotalVox = Nsize1(1)*Nsize1(2)*num_images1;
%Calculate mean intensity of H3K27me3
H3meMeanVal = sum(H3me, "all")/Sumpositive;
%Subtract mean value from the original image
H3meMean = (H3me - H3meMeanVal).*(H3me>0);
%Calculate mean intensity of H3K27ac
H3acMeanVal = sum(H3ac, "all")/Sumpositive;
%Subtract mean value from the original image
H3acMean = (H3ac - H3acMeanVal).*(H3ac>0);
%Calculate cross correlation
Cross = sum(H3meMean.*H3acMean, 'all');
SumA = sum(H3meMean.*H3meMean, "all" );
SumB = sum(H3acMean.*H3acMean, "all" );
CoMat(SampleNo)= Cross/sqrt(SumA*SumB);

SampleNo
end
writematrix(CoMat,"correlation.xlsx")
%%
save('myWorkspace.mat')
%%
%figHandles = findall(groot, 'Type', 'figure');
figHandles = findobj('Type', 'figure');
for i = 1:length(figHandles)
    savefig(figHandles(i), sprintf('Figure%d.fig', i));
end
