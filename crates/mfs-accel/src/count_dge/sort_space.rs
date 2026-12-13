//! Select the final sort path before any temporary BAM is opened.
use super::CountDgeSpec;
use std::{ffi::CString, fs, io, os::unix::ffi::OsStrExt, os::unix::fs::MetadataExt, path::Path};

const MIB: u64 = 1 << 20;

#[derive(Clone, Copy)]
struct Volume {
    dev: u64,
    free: u64,
    memory: bool,
}

fn volume(path: &Path) -> io::Result<Volume> {
    let dev = fs::metadata(path)?.dev();
    let name = CString::new(path.as_os_str().as_bytes())?;
    let mut info = std::mem::MaybeUninit::<libc::statfs>::uninit();
    // SAFETY: name is NUL-terminated and statfs initializes info on success.
    let info = unsafe {
        if libc::statfs(name.as_ptr(), info.as_mut_ptr()) != 0 {
            return Err(io::Error::last_os_error());
        }
        info.assume_init()
    };
    #[cfg(target_os = "linux")]
    let memory = matches!(info.f_type as u32, 0x01021994 | 0x858458f6); // tmpfs, ramfs
    #[cfg(target_os = "macos")]
    let memory = info.f_fstypename.starts_with(&[116, 109, 112, 102, 115, 0]);
    #[cfg(not(any(target_os = "macos", target_os = "linux")))]
    let memory = true;
    let free = (info.f_bavail as u128)
        .saturating_mul(info.f_bsize as u128)
        .min(u64::MAX as u128) as u64;
    Ok(Volume { dev, free, memory })
}

pub(super) struct Plan<'a> {
    pub bucket: bool,
    pub scratch: &'a Path,
    pub reserve_mb: usize,
}

// While sorting one bucket the raw set, its largest sorted replacement
// and sort spill may coexist. During cat all sorted buckets and output coexist.
fn fits(bucket: bool, size: u64, tmp: Volume, out: Volume) -> bool {
    let scratch_peak = if bucket { size.saturating_mul(3) } else { size };
    let peak = if tmp.dev == out.dev {
        scratch_peak.max(size.saturating_mul(2))
    } else {
        scratch_peak
    };
    tmp.free >= peak && out.free >= size
}

pub(super) fn plan<'a>(
    spec: &CountDgeSpec,
    targets: usize,
    tmp: &'a Path,
    out: &'a Path,
) -> Plan<'a> {
    let mut plan = Plan {
        bucket: false,
        scratch: tmp,
        reserve_mb: 0,
    };
    if !spec.sort_out_bam {
        return plan;
    }
    let size = spec.inputs.iter().try_fold(0u64, |n, i| {
        fs::metadata(&i.bam).map(|m| n.saturating_add(m.len()))
    });
    let (Ok(size), Ok(mut scratch), Ok(output)) = (size, volume(tmp), volume(out)) else {
        eprintln!("count-dge: cannot verify scratch space, using piped sort");
        return plan;
    };
    // Allow 50% growth for tags and lower compression. Actual size varies.
    let copy = size.saturating_add(size / 2);
    let request = targets >= 2
        && match std::env::var("MFSFLOW_BUCKET_SORT").as_deref() {
            Ok("0") => false,
            Ok("1") => true,
            _ => size >= 256 * MIB,
        };
    plan.bucket = request && !scratch.memory && fits(true, copy, scratch, output);
    if request && !plan.bucket {
        eprintln!("count-dge: using piped sort because scratch is RAM-backed or bucket space is insufficient");
    }
    if !plan.bucket
        && scratch.dev != output.dev
        && !output.memory
        && (scratch.memory || scratch.free < copy)
        && fits(false, copy, output, output)
    {
        eprintln!(
            "count-dge: redirecting sort spill from {} to {}",
            tmp.display(),
            out.display()
        );
        plan.scratch = out;
        scratch = output;
    }
    if !fits(plan.bucket, copy, scratch, output) {
        eprintln!(
            "Warning: estimated sort space exceeds free space, check scratch and output capacity"
        );
    }
    let ram_copies = usize::from(scratch.memory) + usize::from(output.memory);
    plan.reserve_mb = (copy.div_ceil(MIB) as usize).saturating_mul(ram_copies);
    if ram_copies > 0 {
        eprintln!("Warning: RAM-backed sort spill or output, estimated RAM storage {} MiB. Check job memory and tmpfs capacity.",plan.reserve_mb);
    }
    eprintln!("count-dge: estimated tagged copy {} MiB, scratch peak {} MiB ({} MiB free), output {} MiB free, same device={}",
        copy.div_ceil(MIB),copy.saturating_mul(if plan.bucket{3}else if scratch.dev==output.dev{2}else{1}).div_ceil(MIB),scratch.free/MIB,output.free/MIB,scratch.dev==output.dev);
    plan
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn storage_peaks() {
        let out = Volume {
            dev: 1,
            free: 100,
            memory: false,
        };
        let tmp = Volume {
            dev: 2,
            free: 299,
            memory: false,
        };
        assert!(!fits(true, 100, tmp, out));
        assert!(fits(true, 100, Volume { free: 300, ..tmp }, out));
        assert!(fits(false, 100, tmp, out));
        assert!(!fits(false, 100, out, out));
    }
}
