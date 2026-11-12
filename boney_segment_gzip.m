function varargout = boney_segment_gzip(action,P,varargin)
%boney_segment_gzip. Handling of compressed NIfTI files (.nii.gz).
% Filenames are always given without .gz (e.g. 'c1x.nii') and the
% functions handle the uncompressed and the compressed version.
%
%  tf   = boney_segment_gzip('exist' ,P)     % .nii or .nii.gz exist
%  P    = boney_segment_gzip('file'  ,P)     % existing version (.nii first)
%  Ptmp = boney_segment_gzip('gunzip',P)     % temporarily uncompress files
%                                            % that only exist as .nii.gz
%  P    = boney_segment_gzip('gzip'  ,P)     % compress existing .nii files
%                                            % (the .nii file is removed)
%  P    = boney_segment_gzip('gzipnew',pth,ff,t0)
%                                            % compress boney volumes of
%                                            % subject ff in pth written
%                                            % after t0 (datenum)
%         boney_segment_gzip('delete',P)     % delete .nii and .nii.gz
%
%  P    .. filename or cellstr (of .nii files)
%  Ptmp .. cellstr of temporarily uncompressed files (to be deleted later)
% _________________________________________________________________________
%
% Robert Dahnke & Polona Kalc
% Structural Brain Mapping Group (https://neuro-jena.github.io)
% Departments of Neurology and Psychiatry
% Jena University Hospital
% _________________________________________________________________________

  if strcmp(action,'gzipnew')
    varargout{1} = gzipNew(P,varargin{:});
    return
  end

  ischr = ischar(P);
  if ischr, P = {P}; end
  P = regexprep(P,'\.gz$','');

  switch action
    case 'exist'
      out = cellfun(@(f) exist(f,'file')>0 || exist([f '.gz'],'file')>0, P);
    case 'file'
      out = P;
      for fi = 1:numel(P)
        if ~exist(P{fi},'file') && exist([P{fi} '.gz'],'file')
          out{fi} = [P{fi} '.gz'];
        end
      end
    case 'gunzip'
      out = {};
      for fi = 1:numel(P)
        if ~exist(P{fi},'file') && exist([P{fi} '.gz'],'file')
          gunzip([P{fi} '.gz']);
          out{end+1} = P{fi}; %#ok<AGROW>
        end
      end
      ischr = false;
    case 'gzip'
      out = P;
      for fi = 1:numel(P)
        if exist(P{fi},'file')
          gzip(P{fi});
          delete(P{fi});
          out{fi} = [P{fi} '.gz'];
        elseif exist([P{fi} '.gz'],'file')
          out{fi} = [P{fi} '.gz'];
        end
      end
    case 'delete'
      for fi = 1:numel(P)
        if exist(P{fi},'file'),         delete(P{fi}); end
        if exist([P{fi} '.gz'],'file'), delete([P{fi} '.gz']); end
      end
      return
    otherwise
      error('boney:segment_gzip:unknownAction','Unknown action "%s".',action);
  end

  if ischr && iscell(out), out = out{1}; end
  varargout{1} = out;
end
%=======================================================================
function Pgz = gzipNew(pth,ff,t0)
%gzipNew. Compress the volumes of subject ff written by cat_io_writenii
% (e.g. bonemarrow_ff.nii, rbonemarrow_ff_affine.nii) after t0. The name
% has to match exactly to avoid conflicts with other subjects in the same
% directory (e.g. of parallel processes).
  Pgz = {};
  if ~exist(pth,'dir'), return; end
  files = dir(fullfile(pth,'*.nii'));
  expr  = ['^[A-Za-z0-9]+_' regexptranslate('escape',ff) '(_affine|_rigid)?\.nii$'];
  for fi = 1:numel(files)
    if ~isempty(regexp(files(fi).name,expr,'once')) && files(fi).datenum >= t0 - 1/86400
      Pgz{end+1} = boney_segment_gzip('gzip',fullfile(pth,files(fi).name)); %#ok<AGROW>
    end
  end
end
