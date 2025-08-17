%Clear memory
clear

%Nucleus mask image acquired (smaller image, e.g. 512X512)
%Obrain information of image file
fname1 = 'cp_masks.tif';

%Obtain image information
info1 = imfinfo(fname1);
%Number of images in the stack is obrained as "num_images"7
num_images1 = numel(info1);
%Read the first TIF image to "Isize"
Isize1 = imread(fname1);
%Obtain pixel sizes in X and Y axis of "Isize"
Nsize1 = size(Isize1);

%Prepare 3D matrix for processing
imagebuffer1 = zeros(Nsize1(1), Nsize1(2), num_images1);

%Repeat steps for each XY image
for k = 1:num_images1
    %kth image in the stack is stored in the matrix "imagebuffer"
    imagebuffer1(:,:,k) = imread(fname1, k, 'Info', info1);
end
%%
%GFP/YFP image data acquired (smaller image, e.g. 512X512)

%Obrain information of image file
fname2 = 'GFP.tif';
%Obtain image information
info2 = imfinfo(fname2);
%Number of images in the stack is obrained as "num_images"
num_images2 = numel(info2);
%Read the first TIF image to "Isize"
Isize2 = imread(fname2);
%Obtain pixel sizes in X and Y axis of "Isize"
Nsize2 = size(Isize2);

%Prepare 3D matrix for processing
imagebuffer2 = zeros(Nsize2(1), Nsize2(2), num_images2);

%Repeat steps for each XY image
for k = 1:num_images2
    %kth image in the stack is stored in the matrix "imagebuffer"
    imagebuffer2(:,:,k) = imread(fname2, k, 'Info', info2);
end

%Display z-projection image of labeled neurons
imagemax1 = max(imagebuffer2, [], 3);
imagemax2 = max(imagebuffer2,[], 'all');
imagemax3 = uint8(imagemax1/imagemax2*255);
figure;
imshow(imagemax3)
%%

%Perform image thresholding to generate binary images of GFP/YFP-labeled
%neurons
imagebuffer3 = zeros(Nsize2(1), Nsize2(2), num_images2);
for k =1:num_images2
    thresh = multithresh(imagebuffer2(:,:,k),2);
    %the smaller value of two thresholds is stored in "stthresh"
    stthresh = thresh(1);
    Ithresh = imagebuffer2(:,:,k) > stthresh*1.5;
    imagebuffer3(:,:,k) = Ithresh;
end
%Display binary z-projection image
figure;
imshow(imagebuffer3(:,:,60))
imagemax4 = max(imagebuffer2(:,:,60),[], 'all');
imagemax5 = uint8(imagebuffer2(:,:,60)/imagemax4*255);
figure;
imshow(imagemax5)

%%
%Start identification of labeled segmented objects
MaxobjN = max(imagebuffer1, [], 'all');
%Prepare matrix to store data
GRRatio = zeros(MaxobjN, 1);
SizeObj = zeros(MaxobjN, 1);
imagebuffer6 = zeros(Nsize1(1), Nsize1(2), num_images2);
imagebuffer7 = zeros(Nsize1(1), Nsize1(2), num_images2);

%Extract masks one by one and confirm their identity as appropriate masks
CountObj = 0;
CountEnd = 0;

MaxobjN

for k = 1:MaxobjN
    %Extract kth mask object
    imagebuffer4 = imagebuffer1 == k;
    %Eliminate single voxel noise
    imagebuffer4B = bwlabeln(imagebuffer4);
    MaxmaskNo = max(imagebuffer4B, [], 'all');
    Masksize = zeros(MaxmaskNo,1);
    for kk = 1:MaxmaskNo
        Masksize(kk) = sum(imagebuffer4B==kk,'all');
    end
    [~, maxN] = max(Masksize);
    imagebuffer4 = imagebuffer4B == maxN;
    %Count pixel size of the mask
    RedN = sum(imagebuffer4>0, 'all');
    %Generate overlap of kth mask and GFP/YFP-positive voxels
    imagebuffer5 = imagebuffer4.*imagebuffer3;
    %Calculate total voxel in the overlapped volume
    RedGrnN = sum(imagebuffer5>0, 'all');
    %Calculate (red+green)/red ratio
    GRRatio(k) = RedGrnN/RedN;
    %Calculate the size of mask voxels
    SizeObj(k) = RedN;
    
    %Judge if the mask belongs to GFP/YFP-positive neurons
    if GRRatio(k)>0.4 && SizeObj(k) > 14000 
        %Record the object number
        CountObj = CountObj +1;
        %Add the mask to a new image stack
        imagebuffer6 = imagebuffer6 + imagebuffer4*CountObj; 
        
        %Search the edge of image field containing kth mask
        %make Z projection image
        Zproj = max(imagebuffer4,[], 3);
        %Calculate sum of the pixel along rows
        ZprojX = sum(max(Zproj, [],1));
        %Calculate pixel numbers in the first and last rows
        ZprojXedge = sum(Zproj(1,:))+sum(Zproj(Nsize1(1),:));
        %Calcumate sum of the pixel along columns
        ZprojY = sum(max(Zproj, [],2));
        %Calculate pixel numbers in the first and last columns
        ZprojYedge = sum(Zproj(:,1))+sum(Zproj(:,Nsize1(2)));
        %Add ratio in row and column directions 
        %if this ratio is high, the nucleus is too close to the image edge
        ZprojXYratio = ZprojXedge/ZprojX + ZprojYedge/ZprojY;

        %Projection to z-axis is generated
        Zprofile = squeeze(sum(sum(imagebuffer4, 1),2));
        %Find range of nucleus image
        Zrange = find(Zprofile>0);
        %Find the largest cross section of nucleus
        MaxZrange = max(Zprofile);
        %Calcumate cross section area in the bottom and top planes
        FirstZ = Zprofile(min(Zrange));
        LastZ = Zprofile(max(Zrange));
        
        %Check if the nucleus is too close to either top or bottm plane
        %or to the edge of XY plane
        if FirstZ<MaxZrange*0.3 && LastZ<MaxZrange*0.3 &&  ZprojXYratio <0.3
            %Count the nucleus away from the image edge
            CountEnd = CountEnd+1;
            %Store size of kth mask
            SelSizeObj(CountEnd) = SizeObj(k);
            %Store image of kth mask with incremental intensity
            imagebuffer7 = imagebuffer7 + imagebuffer4*CountEnd; 
        end

    end
k    
end
CountEnd

%%

%Output image of nucleus with appropriate size and overlap with GFP image
outputFileName1 = 'result_binal1.tif';
for k = 1:num_images1
    imwrite(uint16(imagebuffer6(:,:,k)), outputFileName1, 'WriteMode', 'append', 'Compression','none');
end
%Output image of nucleus not close to the image edge
outputFileName1 = 'result_binal2.tif';
for k = 1:num_images1
    imwrite(uint16(imagebuffer7(:,:,k)), outputFileName1, 'WriteMode', 'append', 'Compression','none');
end

%%
%Input high resolution nucleus image

%Obrain information of image file (high resolution, e.g. 1024X1024)
fname3 = 'H3K27me3.tif';
%Obtain image information
info3 = imfinfo(fname3);
%Number of images in the stack is obrained as "num_images"
num_images3 = numel(info3);
%Read the first TIF image to "Isize"
Isize3 = imread(fname3);
%Obtain pixel sizes in X and Y axis of "Isize"
Nsize3 = size(Isize3);

%Prepare 3D matrix for processing
imagebuffer8 = zeros(Nsize3(1), Nsize3(2), num_images3);
%Repeat steps for each XY image
for k = 1:num_images3
    %kth image in the stack is stored in the matrix "imagebuffer"
    imagebuffer8(:,:,k) = imread(fname3, k, 'Info', info3);
end

%%

%Image processing with high resolution nuclear image

%Expand small size mask image to make large masks
imagebuffer9 = imresize3(imagebuffer7,[Nsize3(1) Nsize3(2) num_images3]);
%Define structure element for image opening
se1 = strel('sphere', 1);
%Prepare X, Y, Z direction limit vectors
Xmin=zeros(CountEnd,1);Xmax=zeros(CountEnd,1);
Ymin=zeros(CountEnd,1);Ymax=zeros(CountEnd,1);
Zmin=zeros(CountEnd,1);Zmax=zeros(CountEnd,1);

%Process nuclear images one by one
for k = 1:CountEnd
%for k = 1:1
    %Extract kth nuclear mask
    imagebox1 = imagebuffer9 == k;
    %By image expansion, some single voxel noise may be induced
    %Next image opening procedure is necessary to remove voxel noise
    imagebox1 = imopen(imagebox1, se1);
    %Calculate image egde containing the nucleus
    %Project image to z-axis
    XYproj = squeeze(max(max(imagebox1,[],1), [],2));
    %Find the first z-plane of the nucleus
    Zmin(k) = find(XYproj, 1 );
    %Find the last z-plane of the nucleus
    Zmax(k) = find(XYproj, 1, "last" );
    %Project image to XY-plane
    Iproj = max(imagebox1,[], 3);
    %XY data projected to column direction
    ZXproj = squeeze(max(Iproj, [], 2));
    %XY data projected to row direction
    ZYproj = squeeze(max(Iproj, [], 1));
    %Find the first pixel of nucleus in row direction
    Xmin(k) = find(ZXproj,1);
    %Find the last pixel of nucleus in row direction
    Xmax(k) = find(ZXproj,1, "last");
    %Find the first pixel of nucleus in column direction
    Ymin(k) = find(ZYproj,1);
    %Find the last pixel of nucleus in column direction
    Ymax(k) = find(ZYproj,1,"last");
end

%Calculate  maximal nucleus width in X and Y direction
Xwidth = max(Xmax-Xmin)+1;
Ywidth = max(Ymax-Ymin)+1;
%Calculate the number of images alinzed in X and Y directions
%to place multiple image
ImageNo = ceil(sqrt(CountEnd));
%Prepare 2D image matrix for assembling all nucleus in one XY image
Panel = zeros(Xwidth*ImageNo,Ywidth*ImageNo);

for k = 1:CountEnd
%for k = 1:1
    %Extract kth high-res mask
    imagebox1 = imagebuffer9 == k;
    %Extact kth high-res nuclear image
    imagebuffer11 = imagebox1 .*imagebuffer8;
    %Prepare image stacks for kth nuclear image
    imagebox2 = zeros(Xmax(k)-Xmin(k)+5, Ymax(k)-Ymin(k)+5, Zmax(k)-Zmin(k)+5);
    imagebox3 = zeros(Xmax(k)-Xmin(k)+5, Ymax(k)-Ymin(k)+5, Zmax(k)-Zmin(k)+5);
    %Put nuclear image and mask image to the image stack
    imagebox2(3:Xmax(k)-Xmin(k)+3,3:Ymax(k)-Ymin(k)+3,3:Zmax(k)-Zmin(k)+3) = imagebuffer11(Xmin(k):Xmax(k), Ymin(k):Ymax(k), Zmin(k):Zmax(k));
    imagebox3(3:Xmax(k)-Xmin(k)+3,3:Ymax(k)-Ymin(k)+3,3:Zmax(k)-Zmin(k)+3) = imagebox1(Xmin(k):Xmax(k), Ymin(k):Ymax(k), Zmin(k):Zmax(k));
    
    %If image size is less than 150 pixels in both x and y direction,
    %imagestack size is increased to 150X150
    if Xmax(k)-Xmin(k)+5<150 && Ymax(k)-Ymin(k)+5<150
        imagebuffer150 = zeros(150,150,Zmax(k)-Zmin(k)+5);
        imagebuffer150mask = zeros(150,150,Zmax(k)-Zmin(k)+5);
        Xmin2 = 75-floor((Xmax(k)-Xmin(k)+5)/2); Xmax2 = Xmin2 + Xmax(k)-Xmin(k)+5-1;
        Ymin2 = 75-floor((Ymax(k)-Ymin(k)+5)/2); Ymax2 = Ymin2 + Ymax(k)-Ymin(k)+5-1;
        imagebuffer150(Xmin2:Xmax2, Ymin2:Ymax2, :) = imagebox2;
        imagebuffer150mask(Xmin2:Xmax2, Ymin2:Ymax2, :) = imagebox3;
    end
    %If image size is less than 150 pixels in x direction,
    %imagestack size is increased to 150 in x direction
    if Xmax(k)-Xmin(k)+5<150 && Ymax(k)-Ymin(k)+5>=150
        imagebuffer150 = zeros(150,Ymax(k)-Ymin(k)+5,Zmax(k)-Zmin(k)+5);
        imagebuffer150mask = zeros(150,Ymax(k)-Ymin(k)+5,Zmax(k)-Zmin(k)+5);
        Xmin2 = 75-floor((Xmax(k)-Xmin(k)+5)/2); Xmax2 = Xmin2 + Xmax(k)-Xmin(k)+5-1;        
        imagebuffer150(Xmin2:Xmax2, :, :) = imagebox2;
        imagebuffer150mask(Xmin2:Xmax2, :, :) = imagebox3;
    end
    %If image size is less than 150 pixels in y direction,
    %imagestack size is increased to 150 in y direction
    if Xmax(k)-Xmin(k)+5>=150 && Ymax(k)-Ymin(k)+5<150
        imagebuffer150 = zeros(Xmax(k)-Xmin(k)+5,150,Zmax(k)-Zmin(k)+5); 
        imagebuffer150mask = zeros(Xmax(k)-Xmin(k)+5,150,Zmax(k)-Zmin(k)+5); 
        Ymin2 = 75-floor((Ymax(k)-Ymin(k)+5)/2); Ymax2 = Ymin2 + Ymax(k)-Ymin(k)+5-1;
        imagebuffer150(:, Ymin2:Ymax2, :) = imagebox2;
        imagebuffer150mask(:, Ymin2:Ymax2, :) = imagebox3;
    end
    %If image size is more than 150 pixels in both x and y direction,
    %imagestack size is not altered
    if Xmax(k)-Xmin(k)+5>=150 && Ymax(k)-Ymin(k)+5>=150
        imagebuffer150 = imagebox2;
        imagebuffer150mask = imagebox3;
    end
    %Calcumate max pixel value and normalize intensity
    MaxInt = max(imagebuffer150,[],'all');
    B = uint16(max(imagebuffer150,[],3) / MaxInt*4095);
    %Prepare output image properties
    outputname1 = 'nucleus (';
    outputname2 = 'nucleusmask (';
    namenumber = sprintf('%d', k);
    nametif = ').tif';
    outputFileName1 = [outputname1 namenumber nametif];
    outputFileName2 = [outputname2 namenumber nametif];
    imagebuffer150 = uint16(imagebuffer150);
    
    %Write image files for nuclear image and mask image
    imwrite(imagebuffer150 (:,:,1), outputFileName1, 'Compression','none');
    imwrite(imagebuffer150mask(:,:,1), outputFileName2, 'Compression','none');

    for kk = 2:Zmax(k)-Zmin(k)+5
    imwrite(imagebuffer150 (:,:,kk), outputFileName1, 'WriteMode', 'append', 'Compression','none');
    imwrite(imagebuffer150mask(:,:,kk), outputFileName2, 'WriteMode', 'append', 'Compression','none');
    end
    %Calculate row and column number of kth nuclear image
    rowNo = ceil(k/ImageNo);
    colNo = k-(rowNo-1)*ImageNo;
    Nsize4 = size(imagebuffer150);
    %Put kth nuclear image in a large image panel
    Panel(Xwidth*(rowNo-1)+1:Xwidth*(rowNo-1)+Nsize4(1),Ywidth*(colNo-1)+1:Ywidth*(colNo-1)+Nsize4(2))=B;

end
%Output image file of multiple nuclear panel
imwrite(uint16(Panel), 'nucleuspanel.tif', 'Compression','none');

%%
%Output the identified multiple nuclear image after image shrinkage
imagebuffer11 = imresize3(imagebuffer8,[Nsize2(1) Nsize2(2) num_images2]);
imagebuffer12 = (imagebuffer7>0).*imagebuffer11;
outputFileName3 = 'result_binal3.tif';
for k = 1:num_images3
    imwrite(uint16(imagebuffer12(:,:,k)), outputFileName3, 'WriteMode', 'append', 'Compression','none');
end

