#!/usr/bin/env bash
# Build the pipeline container image and push it to ECR.
#
# Usage:
#   AWS_ACCOUNT=123456789012 AWS_REGION=us-east-1 \
#     pipeline_refactor/nextflow/build_and_push.sh [tag]
#
# `tag` defaults to "latest". Run from the repo root (the Docker build context
# must include envs/ and pipeline_refactor/).
set -euo pipefail

TAG="${1:-latest}"
REPO="${ECR_REPO:-aspergillus-bioutility}"
AWS_ACCOUNT="${AWS_ACCOUNT:?set AWS_ACCOUNT to your 12-digit account id}"
AWS_REGION="${AWS_REGION:-us-east-1}"

REGISTRY="${AWS_ACCOUNT}.dkr.ecr.${AWS_REGION}.amazonaws.com"
IMAGE="${REGISTRY}/${REPO}:${TAG}"

# Resolve repo root regardless of where the script is called from.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

echo ">> Ensuring ECR repository '${REPO}' exists"
aws ecr describe-repositories --repository-names "${REPO}" --region "${AWS_REGION}" >/dev/null 2>&1 \
  || aws ecr create-repository --repository-name "${REPO}" --region "${AWS_REGION}" >/dev/null

echo ">> Logging in to ${REGISTRY}"
aws ecr get-login-password --region "${AWS_REGION}" \
  | docker login --username AWS --password-stdin "${REGISTRY}"

echo ">> Building ${IMAGE}"
docker build \
  -f "${REPO_ROOT}/pipeline_refactor/nextflow/Dockerfile" \
  -t "${IMAGE}" \
  "${REPO_ROOT}"

echo ">> Pushing ${IMAGE}"
docker push "${IMAGE}"

echo ">> Done. Use this image in nextflow.config (awsbatch/tower profile) or via:"
echo "   nextflow run ... -profile awsbatch --container ${IMAGE}"
