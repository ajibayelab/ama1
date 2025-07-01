from pathlib import Path


def base_name(file_name: str) -> str:
    """
    base_name returns the file name without the extension.
    This would be really useful for retrieving protein or
    ligand name from the file name; This assumes that the
    file name is the name of the receptor or ligand
    """
    return Path(file_name).stem
