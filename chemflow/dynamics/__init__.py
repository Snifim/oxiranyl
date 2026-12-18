"""Bounded local motion jobs. Replaying a document never launches a simulation."""
from .records import import_pdb, reopen, result


def process(job):
    mode = job["mode"]
    if mode=="reopen":
        return reopen(job["text"])
    if mode=="import":
        record = import_pdb(job)
    elif mode=="anm":
        from .elastic import network
        record = network(job)
    elif mode=="md":
        from .simulate import run
        record = run(job)
    elif mode in ("cp","abl","custom"):
        from . import poses
        record = poses.custom(job["study"], job.get("leaders",False)) if mode=="custom" else getattr(poses,mode)()
    else:
        raise ValueError("Unsupported motion request.")
    return result(record)
