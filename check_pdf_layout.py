import os
from PyPDF2 import PdfReader

def check_pdf_layout(pdf_path):
    reader = PdfReader(pdf_path)
    num_pages = len(reader.pages)
    print(f"PDF has {num_pages} pages.\n")
    for i, page in enumerate(reader.pages):
        text = page.extract_text() or ""
        whitespace_lines = [line for line in text.split('\n') if not line.strip()]
        print(f"--- Page {i+1} ---")
        print(f"Whitespace lines: {len(whitespace_lines)}")
        print(f"First 10 lines:\n{os.linesep.join(text.splitlines()[:10])}")
        print()
        if len(whitespace_lines) > 10:
            print(f"[Warning] Excessive whitespace detected on page {i+1}.")
    print("\nCheck complete.")

if __name__ == "__main__":
    check_pdf_layout("nemos_manuscript.pdf")
