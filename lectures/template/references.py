"""Citations used by the kept example lectures.

Trimmed from the Stanford CS336 lecture repository (spring 2026), keeping only the
entries reachable from lecture_02.py, lecture_10.py, and lecture_17.py.
"""

from edtrace import Reference, url_reference


# For notes
def join(*args):
    return "\n".join(args)


adagrad_2011 = url_reference(
    "https://www.jmlr.org/papers/volume12/duchi11a/duchi11a.pdf",
    authors=["John Duchi", "Elad Hazan", "Yoram Singer"],
    date="2011",
)

sparse_transformer_2019 = url_reference("https://arxiv.org/pdf/1904.10509.pdf", organization="OpenAI", notes=join(
    "Local attention"
))

longformer_2020 = url_reference("https://arxiv.org/pdf/2004.05150.pdf", organization="AllenAI", notes=join(
    "Sliding window (local) attention",
    "Global attention to capture task-specific information",
))

gqa_2023 = url_reference("https://arxiv.org/pdf/2305.13245.pdf", organization="Google", notes=join(
    "Multi-query attention (MQA) speeds up, but less expressive",
    "GQA: use an intermediate (more than one, less than number of heads) number of key-value heads",
    "Experiments on T5",
))

mistral_7b_2023 = url_reference("https://arxiv.org/pdf/2310.06825.pdf", organization="Mistral", notes=join(
    "GQA, sliding window attention",
))

deepseek_v2_2024 = mla_2024 = url_reference("https://arxiv.org/abs/2405.04434")

deepseek_v3_2_2025 = url_reference("https://arxiv.org/abs/2512.02556")

nemotron_3_super_2026 = Reference(
    title="Nemotron 3 Super: Open, Efficient Mixture-of-Experts Hybrid Mamba-Transformer Model for Agentic Reasoning",
    organization="NVIDIA",
    url="https://research.nvidia.com/labs/nemotron/files/NVIDIA-Nemotron-3-Super-Technical-Report.pdf",
    date="2026-03-11",
)

deepseek_v4_2026 = Reference(
    title="DeepSeek-V4: Towards Highly Efficient Million-Token Context Intelligence",
    organization="DeepSeek",
    url="https://huggingface.co/deepseek-ai/DeepSeek-V4-Pro/blob/main/DeepSeek_V4.pdf",
    date="2026-04",
)
