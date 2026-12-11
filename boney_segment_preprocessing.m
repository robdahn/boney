function varargout = boney_segment_preprocessing(P,out,job,outbc,Ptpmfb)
%boney_segment_preprocessing. Call SPM12 or CAT12 segmentation.
%
%  boney_segment_preprocessing(P,out,job[,outbc,Ptpmfb])
%
%  P        .. images that have to be processed
%  out(:).P .. other input files
%  job      .. main job structure with
%   .opts.ctpm    .. TPM selector (0-automatic, 1-default SPM TPM for adults,
%                    2-children, 3-BlaiottaTPM, 4-optimized TPM7blr)
%   .opts.pmethod .. preprocesing method (1-SPM-boney; 2-CAT; 3-CTseg; 4-SPM; 5-CAT-SPM)
%   .opts.bias    .. use strong bias correction (i.e., 40 mm)
%   .opts.spm     .. SPM parameters (see boney_segment)
%  outbc    .. subjects with SPM segmentation but without bias corrected
%               image that is written by the existing SPM parameters
%  Ptpmfb   .. TPM of the automatic fallback (see boney_segment) that is
%               used instead of the automatic TPM selection
%
% SPM is called with one batch for all subjects of a TPM. If this batch 
% fails (e.g. due to a corrupt image), the subjects are processed 
% separately so that only the problematic subject has no segmentation 
% (and gets an error in the main processing). With the default start of
% the affine registration by the head centre of mass (opts.spm.affstart=
% 'com'), SPM is called separately for each subject.
%
% CTseg (pmethod 3) segments CT images by spm_CTseg (CTseg toolbox in
% spm/toolbox/CTseg, see runCTseg) and writes the native classes
% c0[1-6]_<name>_CTseg.nii and the Multi-Brain fit <name>_CTseg.mat (GMM
% and affine parameters, used like the SPM seg8.mat) next to the CT.
%
% Further calls to get default values:
%  Ptpms = boney_segment_preprocessing('tpms');        % TPMs of ctpm 1-4
%  [ok,msg] = boney_segment_preprocessing('ctseg');    % CTseg toolbox and
%           its atlas are available (the atlas is downloaded by spm_CTseg
%           on first use, see boney_segment)
%  ngaus = boney_segment_preprocessing('ngaus',Ptpm);  % default Gaussians
%  [odim,mat] = boney_segment_preprocessing('tpmspace'); % output space of 
%           the affine/warped volumes defined by the first TPM (see tpmSpace)
%  A     = boney_segment_preprocessing('comaffine',Pimg,tpm); % affine start
%           (head centre of mass and exp-scaled 'mni' pre-registration, 
%           tpm loaded by spm_load_priors8; see comAffine)
% _________________________________________________________________________
%
% Robert Dahnke & Polona Kalc
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% _________________________________________________________________________

% TODO:
% * Optimization of the segmentation data storing as one label rather than
%   many segment files.

  % default values
  if ischar(P)
    switch P
      case 'tpms'
        % the 4th TPM is optional (only some SPM installations) and not
        % used by the automatic selection
        varargout{1} = {
          fullfile(spm('dir'),'tpm','TPM.nii')
          fullfile(spm_file(which('cat12'),'fpath'),'templates_MNI152NLin2009cAsym','TPM_Age11.5.nii')
          fullfile(spm('dir'),'tpm','BlaiottaTPM.nii')
          fullfile(spm('dir'),'tpm','mni0R1p5_TPM7blr.nii')
          fullfile(spm('dir'),'tpm','mni0R1p5_TPM11.nii')};
      case 'ngaus'
        % 7-class TPMs with the BlaiottaTPM class order (GM, WM, CSF,
        % soft tissue, fat, skull, background) and 6-class SPM TPMs
        if numel(spm_vol(spm_file(out,'number',''))) == 11
          varargout{1} = [2 2 2 1 1 1 1 1 1 1 7];
        elseif numel(spm_vol(spm_file(out,'number',''))) == 7
          varargout{1} = [2 2 2 3 2 2 7];
        else
          varargout{1} = [2 2 2 3 4 7];
        end
      case 'comaffine'
        varargout{1} = comAffine(out,job);
      case 'tpmspace'
        [varargout{1},varargout{2}] = tpmSpace;
      case 'ctseg'
        [varargout{1},varargout{2}] = CTsegAvailable;
    end
    return
  end

  if ~exist('outbc','var'), outbc = []; end

  % write the bias corrected image if only this one is missing
  for si = 1:numel(outbc)
    writeBiasCorrected(outbc(si));
  end

  if isempty(P), return; end

  %% processing
  Ptpms = boney_segment_preprocessing('tpms');
  switch job.opts.pmethod
    case {1,'spm'}
      % unzip gz files temporary (the original file is kept)
      PCS = P; delunzipped = false(size(P));
      for pi = 1:numel(P)
        [pp,ff,ee] = spm_fileparts(P{pi});
        if strcmp(ee,'.gz')
          PCS{pi} = fullfile(pp,ff);
          if ~exist(PCS{pi},'file')
            delunzipped(pi) = true;
            gunzip(P{pi});
          end
        end
      end

      % TPM for each subject
      Ptpm = cell(size(P));
      for pi = 1:numel(P)
        if exist('Ptpmfb','var') && ~isempty(Ptpmfb)
          Ptpm{pi} = Ptpmfb; % the selection file is updated by boney_segment
        elseif ~isempty(job.opts.spm.tpm) || job.opts.ctpm > 0
          if ~isempty(job.opts.spm.tpm)
            Ptpm{pi} = job.opts.spm.tpm;
          else
            Ptpm{pi} = Ptpms{job.opts.ctpm};
          end
          if ~exist(Ptpm{pi},'file')
            error('boney:preprocessing:missingTPM','TPM "%s" is not available.',Ptpm{pi});
          end
          % remove the selection of a previous automatic run
          if exist(out(pi).P.tpmsel,'file'), delete(out(pi).P.tpmsel); end
        else
          % automatic TPM selection (a corrupt image fails already here)
          try
            [ctpm, tpmsel] = boney_segment_selectTPM(PCS{pi}, job.opts.verb, job.opts.spm.affstart);
          catch e
            reportFailed(PCS(pi),e);
            continue
          end
          tpmsel.fallback = 0;
          tpmsel.tried    = ctpm;
          Ptpm{pi} = Ptpms{ctpm};
          save(out(pi).P.tpmsel,'-struct','tpmsel');
        end
      end

      % run SPM batch (one batch for each TPM)
      valid = ~cellfun('isempty',Ptpm);
      [uTPM,~,tpmi] = unique(Ptpm(valid)); PCSv = PCS(valid);
      for ti = 1:numel(uTPM)
        runSPMbatch(PCSv(tpmi==ti), uTPM{ti}, job.opts);
      end

      for pi = 1:numel(P)
        if delunzipped(pi), delete( PCS{pi} ); end
      end

    case {4,5}
      % RD20261109: SPM (4) = spm_preproc_run with the boney SPM parameters
      % but without the boney extensions (affine start by the head centre of
      % mass, automatic TPM selection and fallback, opts.spm.catseg), and
      % CAT-SPM (5) = cat_spm_preproc_run with opts.spm.CAT, both with
      % the SPM TPM in case of the automatic TPM selection (ctpm 0)
      PCS = P; delunzipped = false(size(P));
      for pi = 1:numel(P)
        [pp,ff,ee] = spm_fileparts(P{pi});
        if strcmp(ee,'.gz')
          PCS{pi} = fullfile(pp,ff);
          if ~exist(PCS{pi},'file')
            delunzipped(pi) = true;
            gunzip(P{pi});
          end
        end
        % remove the selection of a previous automatic run
        if isfield(out(pi).P,'tpmsel') && exist(out(pi).P.tpmsel,'file'), delete(out(pi).P.tpmsel); end
      end
      if ~isempty(job.opts.spm.tpm)
        Ptpm = job.opts.spm.tpm;
      else
        Ptpm = Ptpms{max(1,job.opts.ctpm)};
      end
      if ~exist(Ptpm,'file')
        error('boney:preprocessing:missingTPM','TPM "%s" is not available.',Ptpm);
      end

      if job.opts.pmethod == 4
        opts = job.opts;
        opts.spm.affstart      = 'spm';
        opts.spm.catseg.engine = 'spm';
        runSPMbatch(PCS, Ptpm, opts);
      else
        runCATSPM(PCS, Ptpm, job.opts);
      end

      for pi = 1:numel(P)
        if delunzipped(pi), delete( PCS{pi} ); end
      end

    case {2,'cat'}
      if job.opts.ctpm == 0 || job.opts.ctpm >= 3
        Ptpm = Ptpms{1}; % CAT requires a 6 class TPM
      else
        Ptpm = Ptpms{job.opts.ctpm};
      end
      % RD20261109: The batch tree of CAT depends on the user level at its
      % initialisation (e.g. default level of the GUI or of a parallel
      % worker), whereas boney uses the expert/developer level (to write the
      % classes 4 to 6), so the tree is rebuilt for this level before the
      % batch is created (as by cat12('expert'), but without its window).
      expertgui = max(1,cat_get_defaults('extopts.expertgui'));
      cat_get_defaults('extopts.expertgui',expertgui);
      spm_jobman('initcfg');
      matlabbatch = CAT_preprocessing(P, Ptpm, job.opts.bias, expertgui);
      warning off;
      spm_jobman('run',matlabbatch);
      warning on;

    case {3,'CTseg'}
      % RD20261211: CTseg segmentation of CT images (one call per image)
      runCTseg(P, out, job.opts);
    otherwise
      error('boney:preprocessing:method','Unknown preprocessing method.')
  end

end
%=======================================================================
function runSPMbatch(P,Ptpm,opts)
%runSPMbatch. Run one SPM batch for all images. If it fails (e.g. due to
% a corrupt image), the images are processed separately so that only the
% problematic images remain without segmentation. Images that were
% already segmented by the failed batch are not processed again.
% With the start of the affine registration by the head centre of mass
% (opts.spm.affstart='com'), spm_preproc_run is called directly for each
% image, as the start (job.warp.Affine) is not part of the SPM batch and
% would be the same for all images of a job.
  if isfield(opts.spm,'catseg') && isfield(opts.spm.catseg,'engine') && strcmp(opts.spm.catseg.engine,'cat')
    runCATseg(P,Ptpm,opts);
    return
  end
  if strcmp(opts.spm.affstart,'com') && ~isempty(opts.spm.affreg)
    tpm = spm_load_priors8(Ptpm);
    for pi = 1:numel(P)
      try
        matlabbatch     = SPM_preprocessing(P(pi), Ptpm, opts);
        job             = matlabbatch{1}.spm.spatial.preproc;
        job.warp.Affine = comAffine(P{pi}, tpm);
        warning off;
        spm_preproc_run(job);
        warning on;
      catch e
        warning on;
        reportFailed(P(pi),e)
      end
    end
    return
  end

  matlabbatch = SPM_preprocessing(P, Ptpm, opts);
  t0 = now; %#ok<TNOW1>
  try
    warning off;
    spm_jobman('run',matlabbatch);
    warning on;
  catch e
    warning on;
    if numel(P) == 1, reportFailed(P,e); return; end
    cat_io_cprintf('warn',sprintf(['  SPM segmentation of %d images failed (%s).\n' ...
      '  Process the images separately.\n'], numel(P), e.message));
    for pi = 1:numel(P)
      if isNewFile(spm_file(P{pi},'suffix','_seg8','ext','.mat'),t0) && ...
         isNewFile(spm_file(P{pi},'prefix','c1'),t0)
        continue
      end
      try
        matlabbatch = SPM_preprocessing(P(pi), Ptpm, opts);
        warning off;
        spm_jobman('run',matlabbatch);
        warning on;
      catch e
        warning on;
        reportFailed(P(pi),e)
      end
    end
  end
end
%=======================================================================
function runCATSPM(P,Ptpm,opts)
%runCATSPM. CAT-SPM segmentation (pmethod 5, 2026-11-09) by
% cat_spm_preproc_run with the boney SPM parameters and the processing
% level opts.spm.CAT (0 - original SPM, 1 - CAT legacy, 2 - CAT-SPM).
% Each image is processed
% separately so that only a problematic image remains without segmentation
% (the parallelization is done by boney).
  for pi = 1:numel(P)
    try
      matlabbatch = SPM_preprocessing(P(pi), Ptpm, opts);
      job         = matlabbatch{1}.spm.spatial.preproc;
      job.warp.CAT     = opts.spm.CAT;
      % TODO (RD20261204): boney still uses its own SPM MRF and cleanup (opts.spm.mrf/cleanup, shared with
      % pmethod 4) instead of the CAT-SPM defaults of cat_spm_preproc_run (auto MRF Inf, cleanup 3 = light +
      % brain-specific cleanup, which also moves tissue close to the skull) -> update and test for the bone measures
      for fn = fieldnames(opts.spm.warpx)', job.warp.(fn{1}) = opts.spm.warpx.(fn{1}); end
      job.warp.nproc   = 0;
      warning off;
      cat_spm_preproc_run(job,'run');
      warning on;
    catch e
      warning on;
      reportFailed(P(pi),e)
    end
  end
end
%=======================================================================
function runCTseg(P,out,opts)
%runCTseg. CTseg segmentation of CT images (pmethod 3, RD20261211) by
% spm_CTseg (CTseg toolbox with its bundled Multi-Brain toolbox) with its
% defaults (SPM-aligned atlas 'spm15', header correction, native classes
% only, no deformation). CTseg runs in a temporary subdirectory of each
% image, as it uses fixed names for some files (e.g. mb_fit_CTseg.mat)
% that would collide for CTs in the same directory (parallel processing).
% Afterwards, the native classes are moved next to the CT with the names
% of boney_segment_filenames (out.P.cls and out.P.clsbg, i.e.,
% c0[1-6]_<name>_CTseg.nii) and the Multi-Brain fit (deleted by
% spm_CTseg) is saved as out.P.seg8 (<name>_CTseg.mat). Each image is
% processed separately so that only a problematic image remains without
% segmentation.
  % spm_CTseg puts its bundled Multi-Brain toolbox on top of the path and
  % removes other copies (e.g. spm/toolbox/MB), but its older spm_platform
  % does not support all architectures (e.g. maca64) and would shadow the
  % SPM version in the further processing, i.e., the path is restored
  oldpath     = path;
  restorepath = onCleanup(@() path(oldpath)); %#ok<NASGU>
  [ok,msg]    = CTsegAvailable(true);
  if ~ok, error('boney:preprocessing:CTseg',msg); end
  for pi = 1:numel(P)
    tdir = ''; Ptmp = {};
    try
      % uncompressed input (the original .nii.gz is kept)
      Pct  = out(pi).P.bc;
      Ptmp = boney_segment_gzip('gunzip',Pct);
      [pp,ff] = spm_fileparts(Pct);
      tdir = fullfile(pp,['CTseg_' ff '_tmp']);
      if exist(tdir,'dir'), rmdir(tdir,'s'); end
      mkdir(tdir);

      % spm_CTseg(in, odir, tc, def, correct_header, skullstrip)
      stime = clock; %#ok<CLOCK>
      if opts.verb > 1
        res = spm_CTseg(Pct, tdir, [true false false], false, true, false);
      else
        evalc('res = spm_CTseg(Pct, tdir, [true false false], false, true, false);');
      end

      % move the native classes (GM, WM, CSF, bone, soft tissue, background)
      Pcls = [out(pi).P.cls(:)', {out(pi).P.clsbg}];
      if numel(res.c) ~= numel(Pcls)
        error('boney:preprocessing:CTsegClasses','CTseg returned %d instead of %d classes.',numel(res.c),numel(Pcls));
      end
      for k = 1:numel(Pcls)
        boney_segment_gzip('delete',Pcls{k}); % e.g. an older compressed version
        movefile(res.c{k},Pcls{k});
      end

      % save the Multi-Brain fit with GMM and affine parameters
      fit       = struct('sett',res.sett,'dat',res.dat);
      fit.ctseg = struct('input',Pct,'date',datestr(now,'YYYYmmDD-HHMMSS'), ... %#ok<TNOW1,DATST>
        'ptime',etime(clock,stime),'tc',[true false false],'def',false,'correct_header',true); %#ok<CLOCK,DETIM>
      save(out(pi).P.seg8,'-struct','fit');
      rmdir(tdir,'s');
    catch e
      if ~isempty(tdir) && exist(tdir,'dir'), rmdir(tdir,'s'); end
      cat_io_cprintf('err',sprintf('  CTseg segmentation failed for "%s": %s\n', P{pi}, e.message));
    end
    for ti = 1:numel(Ptmp)
      if exist(Ptmp{ti},'file'), delete(Ptmp{ti}); end
    end
  end
end
%=======================================================================
function [ok,msg] = CTsegAvailable(addpaths)
%CTsegAvailable. Test if the CTseg toolbox (spm/toolbox/CTseg) and its
% default atlas are available. spm_CTseg requires the Shoot and the
% Longitudinal toolbox that are added to the path if addpaths is true.
% The default atlas (models/mu_CTseg_spm15.nii) is downloaded by spm_CTseg
% on first use (ok = true, but msg is set), what should not be done by
% parallel processes at the same time (see boney_segment).
  if ~exist('addpaths','var'), addpaths = false; end
  ok    = true; msg = '';
  ctdir = fullfile(spm('dir'),'toolbox','CTseg');
  if ~exist(fullfile(ctdir,'spm_CTseg.m'),'file')
    ok  = false;
    msg = sprintf(['The CTseg toolbox is not available. Please install it in \n' ...
      '  "%s" \n  (https://github.com/WCHN/CTseg).'],ctdir);
    return
  end
  if addpaths
    tbx = {ctdir, fullfile(spm('dir'),'toolbox','Shoot'), fullfile(spm('dir'),'toolbox','Longitudinal')};
    for ti = 1:numel(tbx)
      if exist(tbx{ti},'dir') && ~contains([pathsep path pathsep],[pathsep tbx{ti} pathsep])
        addpath(tbx{ti});
      end
    end
  end
  if ~exist(fullfile(ctdir,'models','mu_CTseg_spm15.nii'),'file')
    msg = 'The CTseg atlas is downloaded on first use.';
  end
end
%=======================================================================
function runCATseg(P,Ptpm,opts)
%runCATseg. Test option (2026-11-04, opts.spm.catseg): segmentation as
% spm_preproc_run but with the estimation of cat_spm_preproc8 (new stop
% criteria) on the original or SANLM denoised image (.sanlm),
% with the stop criteria .newtol and .tol of cat_spm_preproc8.
% The write step (bias corrected image and classes) and the seg8 file use
% the original image. The affine registration is as in spm_preproc_run
% with the start of opts.spm.affstart ('com' or header origin).
  cs  = cat_io_checkinopt(opts.spm.catseg,struct('sanlm',0,'newtol',1,'tol',1e-4));
  tpm = spm_load_priors8(Ptpm);
  for pi = 1:numel(P)
    try
      matlabbatch = SPM_preprocessing(P(pi), Ptpm, opts);
      job    = matlabbatch{1}.spm.spatial.preproc;
      V      = spm_vol(P{pi});
      fwhm   = job.warp.fwhm; samp = job.warp.samp;
      Affine = eye(4);
      if ~isempty(job.warp.affreg)
        if strcmp(opts.spm.affstart,'com'), Affine = comAffine(P{pi}, tpm); end
        Affine = spm_maff8(V,samp,(fwhm+1)*16,tpm,Affine,job.warp.affreg);
        Affine = spm_maff8(V,samp,fwhm,tpm,Affine,job.warp.affreg);
      end
      Vi = V;
      if cs.sanlm
        Y  = spm_read_vols(V);
        evalc('Y = cat_vol_sanlm(struct(''verb'',0),V,1,Y);');
        Vi.dat = single(Y); Vi.dt = [spm_type('float32') 0]; Vi.pinfo = [1;0;0];
      end
      obj = struct('image',Vi,'fwhm',fwhm,'biasreg',job.channel.biasreg,'biasfwhm',job.channel.biasfwhm, ...
        'tpm',tpm,'lkp',repelem(1:numel(job.tissue),[job.tissue.ngaus]),'reg',job.warp.reg,'samp',samp, ...
        'Affine',Affine,'newtol',cs.newtol,'tol',cs.tol);
      warning off;
      stime = tic;
      res = cat_spm_preproc8(obj);
      res.image = V; res.tseg = toc(stime); % estimation time (test of the stop criteria)
      [pth,nam] = spm_fileparts(P{pi});
      save(fullfile(pth,[nam '_seg8.mat']),'-struct','res', spm_get_defaults('mat.format'));
      tc  = [cat(1,job.tissue(:).native) cat(1,job.tissue(:).warped) zeros(numel(job.tissue),4)];
      spm_preproc_write8(res,tc,job.channel.write,job.warp.write,job.warp.mrf,job.warp.cleanup,job.warp.bb,job.warp.vox);
      warning on;
    catch e
      warning on;
      reportFailed(P(pi),e)
    end
  end
end
%=======================================================================
function Affine = comAffine(P,tpm)
%comAffine. Start of the affine registration of spm_preproc_run that
% replaces its two coarse registrations from the centre of the field of
% view and from the header origin. As in CAT, the head centre of mass
% (cat_vol_set_com) is moved to the centre of mass of the MNI head with
% the mean scaling of the 'mni' affine prior. The start is then registered
% with 'mni' regularisation (fwhm 3, samp 8 and 6) to an exponentially
% scaled copy of the image, exp(I/p) - 1 (p = 99.95th percentile), which
% gives more histogram bins of spm_maff8 to the GM/WM/fat contrast. The
% fine registration with opts.spm.affreg/fwhm/samp on the original image
% is done by spm_preproc_run. On the boney development set (65 scans, each
% with 2 random rigid changes of the header) and the UKB validation set
% (277), this start was the most stable one (only a 90° rotated header
% remained inconsistent) without scaling failures of fatty or large heads.
  V        = spm_vol(P);
  comMNI   = [0; -20; -15];             % centre of mass of the MNI head
  evalc('Acom = cat_vol_set_com(V);');  % translation = com - comMNI
  com      = Acom(1:3,4) + comMNI;
  Affine   = P2M([zeros(6,1); spm_affine_priors('mni')]);
  Affine(1:3,4) = comMNI - Affine(1:3,1:3) * com;

  % exponentially scaled image in memory (dithered as by spm_maff8 for
  % integer data; zeros stay zero and are excluded by spm_maff8)
  Y = single(spm_read_vols(V));
  if spm_type(V.dt(1),'intt')
    warning('off','MATLAB:RandStream:ActivatingLegacyGenerators'); rand('seed',1); %#ok<RAND>
    Y = Y + single(rand(size(Y))*V.pinfo(1) - V.pinfo(1)/2) .* single(Y~=0);
  end
  Y(~isfinite(Y) | Y<0) = 0;
  Ys = sort(Y(Y>0)); p = Ys(max(1,round(numel(Ys)*0.9995))); clear Ys
  Vexp       = V;
  Vexp.dat   = exp(min(Y/p,2)) - 1;     % limit outliers (> 2p)
  Vexp.dt    = [spm_type('float32') 0];
  Vexp.pinfo = [1;0;0];
  clear Y

  fwhm = 3; % rough 'mni' pre-registration
  evalc('Affine = spm_maff8(Vexp,8,(fwhm+1)*16,tpm,Affine,''mni'',80);');
  evalc('Affine = spm_maff8(Vexp,6,(fwhm+1)*16,tpm,Affine,''mni'',80);');
  evalc('Affine = spm_maff8(Vexp,6,fwhm,tpm,Affine,''mni'',80);');
end
%=======================================================================
function M = P2M(P)
%P2M. Affine matrix of the polar decomposition parameters of spm_maff8
% (translation, rotation, log scaling and shearing).
  T  = zeros(3); T([2 3 6]) = -P(4:6); R = expm(T-T');
  T  = zeros(3); T([1 2 3 5 6 9]) = P(7:12); V = expm(T+T'-diag(diag(T)));
  M  = [V*R P(1:3); 0 0 0 1];
end
%=======================================================================
function reportFailed(P,e)
%reportFailed. Report a failed SPM segmentation (or TPM selection) but 
% proceed with the other images (the main processing reports an error for
% this image as its segmentation is missing).
  cat_io_cprintf('err',sprintf('  SPM segmentation failed for "%s": %s\n', P{1}, e.message));
end
%=======================================================================
function [odim,mat] = tpmSpace
%tpmSpace. Bounding box and voxel size of the affine/rigid/warped output 
% space defined by the first TPM (SPM TPM), so that the output is the 
% same for all subjects independent of the TPM used for the segmentation 
% (automatic TPM selection and fallback). The grid is defined as in 
% spm_preproc_write8 for the default bb = NaN(2,3) and vx = NaN.
  Ptpms     = boney_segment_preprocessing('tpms');
  [bb,vx1]  = spm_get_bbox(spm_vol([Ptpms{1} ',1']), 'old');
  vx        = abs(prod(vx1))^(1/3);
  bb(1,:)   = vx*round(bb(1,:)/vx);
  bb(2,:)   = vx*round(bb(2,:)/vx);
  odim      = abs(round((bb(2,1:3)-bb(1,1:3))/vx))+1;

  mm  = [[bb(1,1) bb(1,2) bb(1,3)
          bb(2,1) bb(1,2) bb(1,3)
          bb(1,1) bb(2,2) bb(1,3)
          bb(2,1) bb(2,2) bb(1,3)
          bb(1,1) bb(1,2) bb(2,3)
          bb(2,1) bb(1,2) bb(2,3)
          bb(1,1) bb(2,2) bb(2,3)
          bb(2,1) bb(2,2) bb(2,3)]'; ones(1,8)];
  vx3 = [[1       1       1
          odim(1) 1       1
          1       odim(2) 1
          odim(1) odim(2) 1
          1       1       odim(3)
          odim(1) 1       odim(3)
          1       odim(2) odim(3)
          odim(1) odim(2) odim(3)]'; ones(1,8)];
  mat = mm/vx3;
  mat(4,:) = [0 0 0 1]; % remove rounding errors (spm_diffeo requires an affine matrix)
end
%=======================================================================
function isnew = isNewFile(P,t0)
%isNewFile. True if the file exists and was written after t0.
  d     = dir(P);
  isnew = ~isempty(d) && d(1).datenum >= t0;
end
%=======================================================================
function writeBiasCorrected(out)
%writeBiasCorrected. Write the bias corrected image m* based on the bias
% field of an existing SPM segmentation (e.g. of a default SPM run that
% does not write the m* image) without changing the segmentation.
% The bias field is reconstructed as in spm_preproc_write8.

  s8 = load(out.P.seg8,'Tbias','image');
  [pp,ff,ee] = spm_fileparts(out.P.org);
  if strcmp(ee,'.gz')
    Porg = fullfile(pp,ff);
    delunzipped = ~exist(Porg,'file');
    if delunzipped, gunzip(out.P.org); end
  else
    Porg = out.P.org; delunzipped = false;
  end
  V    = spm_vol(Porg);
  d    = V.dim(1:3);
  T    = s8.Tbias{1};
  d3   = size(T); d3(end+1:3) = 1;
  B1   = spm_dctmtx(d(1),d3(1));
  B2   = spm_dctmtx(d(2),d3(2));
  B3   = spm_dctmtx(d(3),d3(3));
  Ym   = zeros(d,'single');
  for z = 1:d(3)
    t1  = reshape(reshape(T, d3(1)*d3(2), d3(3)) * B3(z,:)', d3(1), d3(2));
    bf  = exp(B1 * t1 * B2');
    Ym(:,:,z) = single(spm_slice_vol(V, spm_matrix([0 0 z]), d(1:2), 0)) .* bf;
  end
  Vm         = rmfield(V,{'private'});
  Vm.fname   = out.P.bc;
  Vm.dt      = [spm_type('float32') spm_platform('bigend')];
  Vm.pinfo   = [1;0;0];
  Vm.descrip = 'Bias corrected (reconstructed by boney)';
  spm_write_vol(Vm,Ym);
  if delunzipped, delete(Porg); end
end
%=======================================================================
function matlabbatch = SPM_preprocessing(P,Ptpm,opts)
%SPM_preprocessing. Create SPM12 segmentation matlabbatch.
  if isempty(opts.spm.biasfwhm)
    biasfwhm = 60 - 20*opts.bias; % strong bias correction = 40 mm
  else
    biasfwhm = opts.spm.biasfwhm;
  end
  if isempty(opts.spm.ngaus)
    % use default classes (a skull-stripped case is irrelevant here ;-)
    ngaus = boney_segment_preprocessing('ngaus',Ptpm);
  else
    ngaus = opts.spm.ngaus;
  end
  matlabbatch{1}.spm.spatial.preproc.channel.vols        = P;
  matlabbatch{1}.spm.spatial.preproc.channel.biasreg     = opts.spm.biasreg;
  matlabbatch{1}.spm.spatial.preproc.channel.biasfwhm    = biasfwhm;
  matlabbatch{1}.spm.spatial.preproc.channel.write       = [0 1]; % write bias corrected image
  for ti = 1:numel(ngaus)
    matlabbatch{1}.spm.spatial.preproc.tissue(ti).tpm    = {sprintf('%s,%d',Ptpm,ti)};
    matlabbatch{1}.spm.spatial.preproc.tissue(ti).ngaus  = ngaus(ti);
    matlabbatch{1}.spm.spatial.preproc.tissue(ti).native = [ti<numel(ngaus) 0];
    matlabbatch{1}.spm.spatial.preproc.tissue(ti).warped = [0 0];
  end
  matlabbatch{1}.spm.spatial.preproc.warp.mrf            = opts.spm.mrf;
  matlabbatch{1}.spm.spatial.preproc.warp.cleanup        = opts.spm.cleanup;
  matlabbatch{1}.spm.spatial.preproc.warp.reg            = opts.spm.warpreg;
  % subj was more robust compair to the default (=mri)
  matlabbatch{1}.spm.spatial.preproc.warp.affreg         = opts.spm.affreg;
  matlabbatch{1}.spm.spatial.preproc.warp.fwhm           = opts.spm.fwhm;
  % samp=5 was more robust in some UKB cases but more critical in other
  % datasets (e.g. ADNI), so we use the SPM default
  matlabbatch{1}.spm.spatial.preproc.warp.samp           = opts.spm.samp;
  matlabbatch{1}.spm.spatial.preproc.warp.write          = [0 0];
  matlabbatch{1}.spm.spatial.preproc.warp.vox            = NaN;
  matlabbatch{1}.spm.spatial.preproc.warp.bb             = [NaN NaN NaN; NaN NaN NaN];
end
%=======================================================================
function matlabbatch = CAT_preprocessing(P, Ptmp, bias, expertgui)
%CAT_preprocessing. Create CAT12 segmentation matlabbatch.
  matlabbatch{1}.spm.tools.cat.estwrite.data                              = P;
  matlabbatch{1}.spm.tools.cat.estwrite.data_wmh                          = {''};
  matlabbatch{1}.spm.tools.cat.estwrite.nproc                             = 0; % if parallel, then maybe the whole processing
  matlabbatch{1}.spm.tools.cat.estwrite.useprior                          = '';
  matlabbatch{1}.spm.tools.cat.estwrite.opts.tpm                          = {Ptmp};
  matlabbatch{1}.spm.tools.cat.estwrite.opts.affreg                       = 'subj';
  if expertgui == 2
    matlabbatch{1}.spm.tools.cat.estwrite.opts.ngaus                      = [1 1 2 3 4 2];
    matlabbatch{1}.spm.tools.cat.estwrite.opts.warpreg                    = [0 0.001 0.5 0.05 0.2];
    matlabbatch{1}.spm.tools.cat.estwrite.opts.redspmres                  = 0;
  else
    matlabbatch{1}.spm.tools.cat.estwrite.opts.biasstr                    = 0.5 + 0.5*bias;
    matlabbatch{1}.spm.tools.cat.estwrite.opts.accstr                     = 0.5;
  end
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.restypes.optimal = [1 0.3];
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.setCOM       = 1;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.APP          = 1070;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.affmod       = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.NCstr        = .5; % faster? - no, better robust 
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.LASstr       = 0.5;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.LASmyostr    = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.gcutstr      = 2;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.cleanupstr   = 0.5;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.BVCstr       = 0.5;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.WMHC         = 2;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.SLC          = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.segmentation.mrf          = 1;
  if expertgui == 2
    matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.T1           = ...
      {fullfile(spm_file(which('cat12'),'fpath'), 'templates_MNI152NLin2009cAsym/T1.nii')};
    matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.brainmask    = ...
      {fullfile(spm_file(which('cat12'),'fpath'), 'templates_MNI152NLin2009cAsym/brainmask.nii')};
    matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.cat12atlas   = ...
      {fullfile(spm_file(which('cat12'),'fpath'), 'templates_MNI152NLin2009cAsym/cat.nii')};
    matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.darteltpm    = ...
      {fullfile(spm_file(which('cat12'),'fpath'), 'templates_MNI152NLin2009cAsym/Template_1_Dartel.nii')};
    matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.shootingtpm  = ...
      {fullfile(spm_file(which('cat12'),'fpath'), 'templates_MNI152NLin2009cAsym/Template_0_GS.nii')};
    matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.regstr       = 0.5;
  else
    matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.regmethod.shooting.shootingtpm = ...
      {fullfile(spm_file(which('cat12'),'fpath'), 'templates_MNI152NLin2009cAsym/Template_0_GS.nii')};
    matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.regmethod.shooting.regstr = 0.5;
  end
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.bb           = 12;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.registration.vox          = 1.5;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.pbtres            = 0.5;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.pbtmethod         = 'pbt2x';
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.SRP               = 30;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.vdist             = 2;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.scale_cortex      = 0.7;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.add_parahipp      = 0.1;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.surface.close_parahipp    = 1;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.admin.experimental        = 0; 
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.admin.new_release         = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.admin.lazy                = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.admin.ignoreErrors        = 1; %
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.admin.verb                = 2;
  matlabbatch{1}.spm.tools.cat.estwrite.extopts.admin.print               = 2;
  matlabbatch{1}.spm.tools.cat.estwrite.output.BIDS.BIDSno                = 1;
  matlabbatch{1}.spm.tools.cat.estwrite.output.surface                    = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.surf_measures              = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.neuromorphometrics                       = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.lpba40                                   = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.cobra                                    = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.hammers                                  = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.thalamus                                 = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.thalamic_nuclei                          = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.suit                                     = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.ibsr                                     = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.aal3                                     = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.mori                                     = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.anatomy3                                 = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.julichbrain                              = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.Tian_Subcortex_S4_7T                     = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.Schaefer2018_100Parcels_17Networks_order = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.Schaefer2018_200Parcels_17Networks_order = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.Schaefer2018_400Parcels_17Networks_order = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.Schaefer2018_600Parcels_17Networks_order = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ROImenu.atlases.ownatlas                                 = {''};
  matlabbatch{1}.spm.tools.cat.estwrite.output.GM.native      = 1; % GM
  matlabbatch{1}.spm.tools.cat.estwrite.output.GM.warped      = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.GM.mod         = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.GM.dartel      = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.WM.native      = 1; % WM
  matlabbatch{1}.spm.tools.cat.estwrite.output.WM.warped      = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.WM.mod         = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.WM.dartel      = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.CSF.native     = 1; % CSF
  matlabbatch{1}.spm.tools.cat.estwrite.output.CSF.warped     = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.CSF.mod        = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.CSF.dartel     = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ct.native      = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ct.warped      = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.ct.dartel      = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.pp.native      = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.pp.warped      = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.pp.dartel      = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.WMH.native     = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.WMH.warped     = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.WMH.mod        = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.WMH.dartel     = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.SL.native      = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.SL.warped      = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.SL.mod         = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.SL.dartel      = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.TPMC.native    = 1; % head
  matlabbatch{1}.spm.tools.cat.estwrite.output.TPMC.warped    = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.TPMC.mod       = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.TPMC.dartel    = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.atlas.native   = 0;
  if expertgui == 2
    matlabbatch{1}.spm.tools.cat.estwrite.output.atlas.warped = 0;
    matlabbatch{1}.spm.tools.cat.estwrite.output.atlas.dartel = 0;
  end
  matlabbatch{1}.spm.tools.cat.estwrite.output.label.native   = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.label.warped   = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.label.dartel   = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.labelnative    = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.bias.native    = 1; % image (m*)
  matlabbatch{1}.spm.tools.cat.estwrite.output.bias.warped    = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.bias.dartel    = 0; 
  matlabbatch{1}.spm.tools.cat.estwrite.output.las.native     = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.las.warped     = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.las.dartel     = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.jacobianwarped = 0;
  matlabbatch{1}.spm.tools.cat.estwrite.output.warps          = [1 0]; % normalization ???
  matlabbatch{1}.spm.tools.cat.estwrite.output.rmat           = 0;
end
