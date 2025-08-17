%Clear memory
clear
NucNo = 10;
%Specify the threshold by coefficient 'coeff'
%for K9 staining coeff = 0.4
%for K27 staining coeff = 1.2
coeff = 1.2;

%Prepare vector for storing number of segmented volumes
RecN = zeros(NucNo,1);
%Create file name components
inputname1 = 'nucleus (';
inputname2 = 'nucleusmask (';
outputname = 'result_seg (';
nametif = ').tif';

%Prepare structure elements
Sphere8 = strel("sphere", 4);
Sphere12 = strel("sphere", 6);
Sphere16 = strel("sphere", 8);
Sphere20 = strel("sphere", 10);

%Prepare cell and matrix to save data for each nucleus
StoreCell = cell(1,NucNo);
ObjRecN = zeros(1,NucNo);
for SampleNo = 1:NucNo
%Read image stacks for each nucleus and each nucleusmask
%Create file name such as "nucleus (1).tif" and "nucleusmask (1).tif"
namenumber = sprintf('%d', SampleNo);
fname1= [inputname1 namenumber nametif];
fname2= [inputname2 namenumber nametif];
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
    %kth image in the stack is stored in the matrix "imagebuffer"
    imagebuffer1(:,:,k) = imread(fname1, k, 'Info', info1);
    imagebuffer2(:,:,k) = imread(fname2, k, 'Info', info2);
end

%%

%Convert voxel size : 0.0497184, 0.0497184, 0.1250000 to 0.0497184, 0.0497184, 0.0497184
%This makes z-width equal to xy-pixel size
N = round(num_images1*2.5);
imagebuffer3 = imresize3(imagebuffer1,[Nsize1(1) Nsize1(2) N]);
imagebuffer4 = imresize3(imagebuffer2,[Nsize1(1) Nsize1(2) N]);
%Binarize nucleus mask image and identify the largest object
imagebuffer4B = imagebuffer4>0;
imagebuffer4C = bwlabeln(imagebuffer4B);
ObjNo = max(imagebuffer4C,[], 'all');
ObjSize = zeros(ObjNo,1);
%Calculate voxel size for each isolated object
for kk=1:ObjNo
    ObjSize(kk) = sum(imagebuffer4C == kk, 'all');
end
%Isolate the largest object
[~, ObjMax] = max(ObjSize);
imagebuffer4D = imagebuffer4C == ObjMax;

%Convolution of original images usign Sphere8 and 12
imagebuffer5 = convn(imagebuffer3, Sphere8.Neighborhood);
imagebuffer5 = imagebuffer5(5:Nsize1(1)+4,5:Nsize1(2)+4, 5:N+4);
imagebuffer5B = convn(imagebuffer3, Sphere12.Neighborhood);
imagebuffer5B = imagebuffer5B(7:Nsize1(1)+6,7:Nsize1(2)+6, 7:N+6);

%Convolution of original images usign Sphere16 and 20
imagebuffer5D = convn(imagebuffer3, Sphere16.Neighborhood);
imagebuffer5D = imagebuffer5D(9:Nsize1(1)+8,9:Nsize1(2)+8, 9:N+8);
imagebuffer5E = convn(imagebuffer3, Sphere20.Neighborhood);
imagebuffer5E = imagebuffer5E(11:Nsize1(1)+10,11:Nsize1(2)+10, 11:N+10);

%Convolution of nuclear mask usign Sphere8 and 12
imagebuffer6 = convn(imagebuffer4D, Sphere8.Neighborhood);
imagebuffer6 = imagebuffer6(5:Nsize1(1)+4,5:Nsize1(2)+4, 5:N+4);
imagebuffer6B = convn(imagebuffer4D, Sphere12.Neighborhood);
imagebuffer6B = imagebuffer6B(7:Nsize1(1)+6,7:Nsize1(2)+6, 7:N+6);

%Convolution of nuclear mask usign Sphere16 and 20
imagebuffer6D = convn(imagebuffer4D, Sphere16.Neighborhood);
imagebuffer6D = imagebuffer6D(9:Nsize1(1)+8,9:Nsize1(2)+8, 9:N+8);
imagebuffer6E = convn(imagebuffer4D, Sphere20.Neighborhood);
imagebuffer6E = imagebuffer6E(11:Nsize1(1)+10,11:Nsize1(2)+10, 11:N+10);

%Subtract small sphere from large sphere
imagebuffer7B = imagebuffer5./imagebuffer6-(imagebuffer5B-imagebuffer5)./(imagebuffer6B - imagebuffer6);
imagebuffer7E = imagebuffer5D./imagebuffer6D-(imagebuffer5E-imagebuffer5D)./(imagebuffer6E - imagebuffer6D);

%Remove NaN and Inf values
imagebuffer7B(isnan(imagebuffer7B))=0;imagebuffer7B(isinf(imagebuffer7B))=0;imagebuffer7B= imagebuffer7B.*(imagebuffer7B>0);
imagebuffer7E(isnan(imagebuffer7E))=0;imagebuffer7E(isinf(imagebuffer7E))=0;imagebuffer7E= imagebuffer7E.*(imagebuffer7E>0);

%%
%Make products of size mask and original image
imagebuffer8B = imagebuffer7B.*imagebuffer3;
imagebuffer8E = imagebuffer7E.*imagebuffer3;
%Apply multithreshold function to the filtered images
thresh = zeros(3,N);
threshB = zeros(3,N); 
%Calculate threshold for each z-section
for k = 1:N
    %Check non-zero pixels are present
    if nnz(imagebuffer8B(:,:,k)) > 100
        %Reshape matrix to vector
        imagebuffer8B2 = reshape(imagebuffer8B(:,:,k),[],1);
        %Remove zero-value pixels
        imagebuffer8B2 = imagebuffer8B2(imagebuffer8B2>0);
        %Calculate threshold values
        multiTR = multithresh(imagebuffer8B2,2);
        thresh(1,k) = multiTR(1);
    end
    %Check non-zero pixels are present
    if nnz(imagebuffer8E(:,:,k)) > 100
        %Reshape matrix to vector
        imagebuffer8E2 = reshape(imagebuffer8E(:,:,k),[],1);
        %Remove zero-value pixels
        imagebuffer8E2 = imagebuffer8E2(imagebuffer8E2>0);
        %Calculate threshold values
        multiTR = multithresh(imagebuffer8E2,2);
        thresh(2,k) = multiTR(1);
    end
end

%Sort threshold values at each Z section
threshB(1,:) = sort(thresh(1,:), 'descend');
threshB(2,:) = sort(thresh(2,:), 'descend');
%Pick up upper 5% of threshold values and average
threshC = mean(threshB(:,1:ceil(N/20)),2);
%Binalize each 3D image with obtained thresholds
imagebuffer9B = medfilt3(imagebuffer8B>threshC(1)*coeff);
imagebuffer9E = medfilt3(imagebuffer8E>threshC(2)*coeff);
%Identify objects and add numbers
[imagebuffer10B, ObjNo2] = bwlabeln(imagebuffer9B);
[imagebuffer10E, ObjNo3] = bwlabeln(imagebuffer9E);
%Prepare vectors and matrix
VoxNoB = zeros(1,ObjNo2); VoxNoE = zeros(1,ObjNo3); 
imagebuffer11E = zeros(Nsize1(1), Nsize1(2), N);
imagebuffer11B = zeros(Nsize1(1), Nsize1(2), N);
%For each object, judge it is in a volume range of [524 7152]
%Add each object within the size range to the parental matrix
for k = 1:ObjNo3
    VoxNoE(k) = sum(imagebuffer10E == k, 'all');
    if VoxNoE(k) > 522 && VoxNoE(k) < 7153
        imagebuffer11E = imagebuffer11E + k*(imagebuffer10E == k);
    end
end
%For each object, judge it is in a volume range of [34 522]
%Add each object within the size range to the parental matrix
for k = 1:ObjNo2
    VoxNoB(k) = sum(imagebuffer10B == k, 'all');
    if VoxNoB(k) > 33 && VoxNoB(k) < 523
        imagebuffer11B = imagebuffer11B + k*(imagebuffer10B == k);
    end
end
%Add smaller object image and larger object image and add numbers
imagebuffer13 = bwlabeln((imagebuffer11E+imagebuffer11B)>0);
%Store total object number to the vector "ObjRecN"
ObjRecN(SampleNo) = max(imagebuffer13, [], 'all');
%Count the voxel size for each object and save in "ObjRec"
ObjRec = zeros(1,ObjRecN(SampleNo));
for k = 1:ObjRecN(SampleNo)
    ObjRec(k) = sum(imagebuffer13 == k, 'all');
end
%Store object size in StoreCell
StoreCell{SampleNo} = sort(ObjRec,'descend');

%Prepare imagebuffer
imagebuffer13 = uint16(imagebuffer13);
%Create file name such as "result_seg (1).tif" 
fname3 = [outputname namenumber nametif];
%Save image stack of segmented nucleus
for k = 1:N
    imwrite(imagebuffer13(:,:,k), fname3, 'WriteMode', 'append', 'Compression','none');
end
SampleNo %Output the current cell number

end
%Convert cell to matrix
FinalMatrix = zeros(NucNo, max(ObjRecN));
for k = 1:NucNo
    FinalMatrix(k,1:ObjRecN(k)) = StoreCell{k};
end

%Write matrix as excel file
fname4 = 'nucleus_data2.xlsx';
writematrix(FinalMatrix, fname4,'Sheet',1);