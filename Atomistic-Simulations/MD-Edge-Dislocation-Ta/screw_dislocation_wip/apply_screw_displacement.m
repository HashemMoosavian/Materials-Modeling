%% Analysis Of 2 Dimension Truss
% if you have no support R1=0
% if you have pined support R1=1
% if you have inclined roller support R1=2
clc
clear 
close all
format long
fid=fopen('dumpperfect.xyz');
fgetl(fid);
fgetl(fid);
fgetl(fid);nu=fscanf(fid,'%g',[1,inf]);
fgetl(fid);
er=fscanf(fid,'%g',[2,inf]);
fgetl(fid);
R=fscanf(fid,'%g',4*[1,inf]);
fclose(fid)
nond=size(R,2);

b=2*3.3058*(6)^.5/3;

R=R';
er=er';

fdata = fopen('exp.xyz','w');

fprintf(fdata, '%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c%c'  ,'LAMMPS data file via write_data, version 15 May 2015-ICMS, timestep = 734')

fprintf(fdata, '%c\r\n', ' '  );
fprintf(fdata, '%c\r\n', ' '  );

fprintf(fdata, '%4u%2c%c%c%c%c\r\n', nond , 'atoms' );
fprintf(fdata, '%1u%2c%c%c%c%c%c%c%c%c%c%c\r\n', 1 , 'atom types' );

fprintf(fdata, '%c\r\n', ' '  );

fprintf(fdata, '%12f%12f%2c%c%c%2c%c%c\r\n', er(1,1) , er(1,2) , 'xloxhi'  );
fprintf(fdata, '%12f%12f%2c%c%c%2c%c%c\r\n', er(2,1) , er(2,2) , 'yloyhi'  );
fprintf(fdata, '%12f%12f%2c%c%c%2c%c%c\r\n', er(3,1) , er(3,2) , 'zlozhi'  );

fprintf(fdata, '%c\r\n', ' '  );

fprintf(fdata, '%c%c%c%c%c%c\r\n', 'Masses' );

fprintf(fdata, '%c\r\n', ' '  );

fprintf(fdata, '%u%8.2f\r\n', 1 , 180.95 );

fprintf(fdata, '%c\r\n', ' '  );

fprintf(fdata, '%c%c%c%c%c%2c%2c%c%c%c%c%c\r\n', 'Atoms#atomic' );

fprintf(fdata, '%c\r\n', ' '  );

for i=1:nond
 
    dv = (b/(2*pi))*(atan2(R(i,3),R(i,2)));
    
    fprintf(fdata, '%4u%4u%16f%16f%16f\r\n', i , 1 , R(i,2) , R(i,3) , R(i,4)+dv);
    
    R(i,4)=R(i,4)+ dv;

end

plot3(R(:,2),R(:,3),R(:,4),'o'); axis equal;





