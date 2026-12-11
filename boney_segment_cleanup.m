function Pout = boney_segment_cleanup(Pout,out,job,i,created)
%boney_segment_cleanup. Update Pout structure and clean up files  
%
%  Pout = boney_segment_cleanup(Pout,out,job,i,created)
%
%  created .. files created by boney in this run (files given by the user 
%             or from previous runs are never removed or compressed)
%   .seg  .. the SPM/CAT preprocessing files were created and can be 
%            removed (writeseg==0) or compressed (writeseg==1 & gzip)
%   .bc   .. only the bias corrected image was created (see checkPP)
%   .t0   .. start time of the subject processing (datenum) to compress
%            the boney volumes written in this run (inf - loaded result)
% _________________________________________________________________________
%
% Robert Dahnke & Polona Kalc
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% _________________________________________________________________________


  % xml file and report
  Pout.xml{i}            = out(i).P.xml;
  Pout.reports{i}        = out(i).P.report; 

  if ~exist('created','var'), created = struct(); end
  if ~isfield(created,'seg'), created.seg = false; end
  if ~isfield(created,'bc'),  created.bc  = false; end
  if ~isfield(created,'t0'),  created.t0  = inf;   end
  if ~isfield(job.output,'gzip'), job.output.gzip = 0; end
  isSPM = job.opts.pmethod ~= 2 && ~out(i).CTseg; % only compress SPM files
  % RD20261211: CTseg segments (pmethod 3) also with the background class,
  % but the image (bc) is the original CT that is never changed or removed
  isCTseg = out(i).CTseg && job.opts.pmethod == 3;
  Pcls    = out(i).P.cls;
  if isCTseg && isfield(out(i).P,'clsbg'), Pcls = [Pcls(:)', {out(i).P.clsbg}]; end

  if job.output.writeseg == 1 || ~created.seg
    % compress new SPM segments and bias corrected image
    if job.output.gzip && (isSPM || isCTseg)
      if created.seg
        boney_segment_gzip('gzip',Pcls);
      end
      if (created.seg || created.bc) && isSPM
        boney_segment_gzip('gzip',out(i).P.bc);
      end
    end
    for ci = 1:numel(out(i).P.cls) % 6 classes for BlaiottaTPM
      Pout.cls{ci}{i}    = boney_segment_gzip('file',out(i).P.cls{ci});
    end
  else
    % delete preprocessing segments (in case of writeseg == 2 they are
    % stored in the boneyPPmat file) also older compressed versions
    boney_segment_gzip('delete',Pcls); % 6 classes for BlaiottaTPM
    % delete bias corrected (but not the original CT)
    if ~out(i).CTseg
      boney_segment_gzip('delete',out(i).P.bc);
    end
    % delete SPM mat
    if exist( out(i).P.seg8 , 'file') && strcmp(out(i).P.seg8(end-3:end),'.mat')
      delete( out(i).P.seg8 );
    end
  end


  % boney volume files
  % (writevol: 1-native, 2-affine, 3-warped, 4-affine+warped, 5-all)
  if job.output.writevol && job.output.gzip && ~isinf(created.t0)
    boney_segment_gzip('gzipnew',out(i).P.mripath,out(i).P.orgff,created.t0);
  end
  % (the filenames are missing in loaded results processed without writevol)
  if any(job.output.writevol == [1 5])
    Pout.bone{i} = '';
    if isfield(out(i).P,'bone'), Pout.bone{i} = boney_segment_gzip('file',out(i).P.bone); end
  end
  if any(job.output.writevol == [2 4 5])
    Pout.rbone_affine{i} = '';
    if isfield(out(i).P,'rbone_affine'), Pout.rbone_affine{i} = boney_segment_gzip('file',out(i).P.rbone_affine); end
  end


  % boney surface files
  if job.output.writesurf && job.opts.bmethod == 2
    Pout.bcentral{i}     = out(i).P.central;  
    Pout.bcortex{i}      = out(i).P.cortex;
    Pout.bmarrow{i}      = out(i).P.marrow;
    Pout.bthickness{i}   = out(i).P.thick; 
    Pout.hthickness{i}   = out(i).P.headthick; 
  elseif job.opts.bmethod == 2 % surface processing
    FD = {'central','cortex','marrow','thick','headthick'}; 
    for fdi = 1:numel(FD)
      if isfield(out(i).P,FD{fdi}) && exist( out(i).P.(FD{fdi}) , 'file')
        delete( out(i).P.(FD{fdi}) );
      end
    end
  end

end
