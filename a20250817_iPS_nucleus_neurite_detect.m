%Clear memory
clear

%Read excel file for the position of cell body
Cellposition = readmatrix("cell body position.xlsx");
%Number of cells to analyze
CellNostart = 17;
CellNoend = 17;
RowNo = CellNoend - CellNostart +1;
%Prepare matrix to store final values
Matdata = zeros(RowNo, 50);

%Define structural elements
RadiusA = 2;
RadiusB = 4;
Ratio = 0.625;
SphereA = strel("sphere", RadiusA);
SphereB = strel("sphere", RadiusB);
se1 = strel('sphere',1);
se2 = strel('sphere',2);
se5 = strel('sphere',5);
se15 = strel('sphere',15);
%Define file names
inputname1 = 'neuron';
outputname1 = 'result_binar';
outputname2 = 'skeleton';
outputname3 = 'endpoint';
outputname4 = 'branchpoint';
outputname5 = 'cellbody';
nametif = '.tif';

for cellnumber = CellNostart:CellNoend
%Target cell body position
xpos = Cellposition(cellnumber,1);
ypos = Cellposition(cellnumber,2);
zpos = Cellposition(cellnumber,3);
%Pixel size of image 0.25 in xy, 0.4 in z
%Obrain information of image file
namenumber = sprintf('%d', cellnumber);
fname1 = [inputname1 namenumber nametif];
info = imfinfo(fname1);

%Number of images in the stack is obrained as "num_images"
num_images = numel(info);
%Read the first TIF image to "Isize"
Isize = imread(fname1);
%Obtain pixel sizes in X and Y axis of "Isize"
Nsize = size(Isize);
%Prepare 3D matrix for processing
imagebuffer1 = zeros(Nsize(1), Nsize(2), num_images);

for k = 1:num_images
    imagebuffer1(:,:,k) = imread(fname1, k, 'Info', info);
end

%%
%Adjust sizes of structural elements
ZdiamA = round(RadiusA*Ratio);
ZdiamB = round(RadiusB*Ratio);
SphereAA = imresize3(SphereA.Neighborhood, [RadiusA*2+1 RadiusA*2+1 ZdiamA*2+1]);
SphereBB = imresize3(SphereB.Neighborhood, [RadiusB*2+1 RadiusB*2+1 ZdiamB*2+1]);
%Calculate sphere sizes
SumA = sum(SphereAA, 'all');
SumB = sum(SphereBB, 'all');
%Make convolution with smaller sphere
imagebufferA = convn(imagebuffer1, SphereAA);
imagebufferA = imagebufferA(RadiusA+1:Nsize(1)+RadiusA,RadiusA+1:Nsize(2)+RadiusA, ZdiamA+1:num_images+ZdiamA);
%Make convolution with larger sphere
imagebufferB = convn(imagebuffer1, SphereBB);
imagebufferB = imagebufferB(RadiusB+1:Nsize(1)+RadiusB,RadiusB+1:Nsize(2)+RadiusB, ZdiamB+1:num_images+ZdiamB);
%Subtract shell-enhanced image
imagebuffer2 = imagebufferA/SumA-(imagebufferB-imagebufferA)/(SumB - SumA);
imagebuffer2 = imagebuffer2.*imagebuffer1;
%Remove negative values and normalize intensity
imagebuffer2(imagebuffer2 <0) = 0;
MaxVal = max(imagebuffer2, [], 'all');
imagebuffer3 = uint16(imagebuffer2/MaxVal*4095);


%%
%Apply binalization to each z-section
%Prepare matrix to input images
imagebuffer4 = zeros(Nsize(1), Nsize(2), num_images);
imagebuffer5 = zeros(Nsize(1), Nsize(2), num_images);
%Repeat steps for each XY image to calculate threshold value
for k = 1:num_images
    %Apply singlethreshold to image
    thresh = multithresh(imagebuffer3(:,:,k),2);
    %Make mask image using 1/100 of higher threshold value 
    imagebuffer4(:,:,k)= imagebuffer3(:,:,k)>thresh(1)*0.01; 
    %Process with active countour
    if sum(imagebuffer4(:,:,k), 'all') >0
        imagebuffer5(:,:,k) = activecontour(imagebuffer3(:,:,k), imagebuffer4(:,:,k), 2, 'edge');  
        else
        imagebuffer5(:,:,k) = imagebuffer4(:,:,k);   
    end
end

%%
%Apply gauss filter to binarized image
imagebuffer5 = imgaussfilt3(imagebuffer5);
%Recognize and number isolated voxel clusters
NumObj = bwlabeln(imagebuffer5>0);
%Find the largest label number
N = max(max(max(NumObj)));
%Prepare storage vectors and image matrix
PixN = zeros(N,1); %total voxel size of isolated object
CBpixel = zeros(N,1); %voxel size close to cell body
NumObj2 = zeros(Nsize(1), Nsize(2), num_images);
%Count voxel numbers for each voxel clusters
Count = 1;
for i = 1:N
    %Calculate total voxels for the ith object
    PixN(i) = sum(NumObj==i, 'all');
    %Calculate cell body pixels in the ith object
    CBpixel(i) = sum(NumObj(ypos-20:ypos+20, xpos-20:xpos+20, zpos)==i, 'all');
    %Check if the ojbect is large and contains cell body pixels
    if PixN(i) > 5000 && CBpixel(i) > 0
        %Add this object to the store matrix
        NumObj2 = NumObj2 + (NumObj == i)*Count*255;
        Count = Count +1;
    end
end
%Sort the voxel numbers from large to small
[SortPixN, Order] = sort(PixN, 'descend');
%Fill holes in the object
imagebuffer6 = imclose(NumObj2, se5);
%Show z-projection image
figure
imshow(sum(imagebuffer6,3))

%%
%OUtput image files
outputfile = uint8(imagebuffer6);
fname2 = [outputname1 namenumber nametif];
for k = 1:num_images
    imwrite(outputfile(:,:,k), fname2, 'WriteMode', 'append', 'Compression','none');
end
%%
%Determine new z-slice size
newZ = round(num_images*1.6);
%Resize image to extend in z-direction
imagebuffer7 = imresize3(outputfile, [Nsize(1), Nsize(2), newZ]);
%Increase surface volume
imagebuffer7 = imdilate(imagebuffer7, se1);
%Skeletonize image
imagebuffer8 = bwskel(imagebuffer7>0,'MinBranchLength',10);

%%
%Make cell body structure
CBvol = zeros(Nsize(1), Nsize(2), newZ);
newzpos = round(zpos*1.6);
CBvol(ypos-15:ypos+15, xpos-15:xpos+15, newzpos-15:newzpos+15) = se15.Neighborhood;
%Remove cell body volume from skeleton image
imagebuffer8B = (imagebuffer8 - CBvol)>0;
%From skeleton image, identify endpoints and branchpoints
imagebuffer9 = bwmorph3(imagebuffer8B, 'endpoints');
imagebuffer10 = bwmorph3(imagebuffer8B, 'branchpoints');

%%
%Prepare structural components and dilate skeleton, endpoint, and
%branchpoint
imagebuffer8C = imdilate(imagebuffer8B,se2); %skeleton image
imagebuffer9B = imdilate(imagebuffer9,se2); %endpoint image
imagebuffer10B = imdilate(imagebuffer10,se2); %branchpoint image
%%
%Make matrix values to unsigned 8 bit values
imagebuffer8C  = uint8(imagebuffer8C*255);
imagebuffer9B = uint8(imagebuffer9B*255);
imagebuffer10B = uint8(imagebuffer10B*255);
CBvol = uint8(CBvol*255);

%OUtput image files
fname3 = [outputname2 namenumber nametif]; %skeleton image
fname4 = [outputname3 namenumber nametif]; %endpoint image
fname5 = [outputname4 namenumber nametif]; %branchpoint image
fname6 = [outputname5 namenumber nametif]; %cell body image

%Save skeleton, endpoint, branchpoint, and cell body images
for k = 1:newZ
    imwrite(imagebuffer8C(:,:,k), fname3, 'WriteMode', 'append', 'Compression','none');
    imwrite(imagebuffer9B(:,:,k), fname4, 'WriteMode', 'append', 'Compression','none');
    imwrite(imagebuffer10B(:,:,k), fname5, 'WriteMode', 'append', 'Compression','none');
    imwrite(CBvol(:,:,k), fname6, 'WriteMode', 'append', 'Compression','none');
end

%%
%Calculate voxel numbers belong to objects
imagebuffer11 = (imagebuffer8B - imagebuffer10) > 0; %segment length
imagebuffer11B = bwlabeln(imagebuffer11);
imagebuffer11C = bwlabeln(imagebuffer10);
imagebuffer11D = bwlabeln(imagebuffer9);
Nseg = max(max(max(imagebuffer11B))); %segment number
Nbrnch = max(max(max(imagebuffer11C))); %branch point number 
Nend = max(max(max(imagebuffer11D))); %endpoint number
%Prepare vector with its length of segment number
Matseg = zeros(1,Nseg);
for i = 1:Nseg
    Iseg = imagebuffer11B == i;
    Matseg(i) = sum(Iseg, 'all')*0.25; %Input segment length 0.25 micron = pixel size
end
%Input data to matrix
Matdata(cellnumber, 1:3+Nseg) = [Nseg Nbrnch Nend Matseg]; 


end
%%
%Save data matrix
fname1 = 'Datamatrix.xlsx';
writematrix(Matdata, fname1,'Sheet',1); 

%%
save('myWorkspace.mat')
%%
%figHandles = findall(groot, 'Type', 'figure');
figHandles = findobj('Type', 'figure');
for i = 1:length(figHandles)
    savefig(figHandles(i), sprintf('Figure%d.fig', i));
end