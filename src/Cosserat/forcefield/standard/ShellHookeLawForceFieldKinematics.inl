	double strainEnergyDensityAt(const SectionStrains &q,
								 const StartPoses &starts,
								 const SectionStrains &qRef,
								 const StartPoses &startsRef,
								 const unsigned int strip,
								 const double x,
								 const double lambda) const
	{
		const ShellState state = shellStrainAt(q, starts, strip, x, lambda);
		const ShellState ref = shellStrainAt(qRef, startsRef, strip, x, lambda);
		const Vec12d delta = state.Xi - ref.Xi;
		return 0.5 * delta.dot(materialMatrixForStrip(strip) * delta);
	}

	double drawScalarAt(const SectionStrains &q,
						const StartPoses &starts,
						const SectionStrains &qRef,
						const StartPoses &startsRef,
						const unsigned int strip,
						const double x,
						const double lambda) const
	{
		const ShellState state = shellStrainAt(q, starts, strip, x, lambda);
		const ShellState ref = shellStrainAt(qRef, startsRef, strip, x, lambda);
		const Vec12d delta = state.Xi - ref.Xi;
		if (drawColorQuantity == "strainNorm")
			return delta.norm();
		return 0.5 * delta.dot(materialMatrixForStrip(strip) * delta);
	}

	// PCS strain is discontinuous at an axial section boundary.  The mechanics
	// retains that discontinuity.  For visualization only, project its scalar to
	// shared axial nodes by averaging the two one-sided limits, then linearly
	// interpolate the nodal values inside each section.  This is the usual
	// discontinuous-cell to continuous-vertex post-processing operation.
	double drawOverlayScalarAt(const SectionStrains &q,
							   const StartPoses &starts,
							   const SectionStrains &qRef,
							   const StartPoses &startsRef,
							   const unsigned int strip,
							   const double x,
							   const double lambda) const
	{
		const double u = std::clamp(x, 0.0, 1.0);
		const double epsilon = std::min(1.0e-8, 0.25 / static_cast<double>(nSections));
		const auto nodeScalar = [&](const unsigned int node) {
			const double nodeU = static_cast<double>(node) / static_cast<double>(nSections);
			if (node == 0 || node == nSections)
				return drawScalarAt(q, starts, qRef, startsRef, strip, nodeU, lambda);
			const double left = drawScalarAt(q, starts, qRef, startsRef, strip, nodeU - epsilon, lambda);
			const double right = drawScalarAt(q, starts, qRef, startsRef, strip, nodeU + epsilon, lambda);
			return 0.5 * (left + right);
		};

		const double scaled = u * static_cast<double>(nSections);
		const unsigned int section = std::min<unsigned int>(nSections - 1, static_cast<unsigned int>(scaled));
		const double alpha = std::clamp(scaled - static_cast<double>(section), 0.0, 1.0);
		return (1.0 - alpha) * nodeScalar(section) + alpha * nodeScalar(section + 1);
	}

		void drawStrainEnergyOverlay(
				const sofa::core::visual::VisualParams *vparams,
				const VecCoord &x,
				const ShellHookeLawForceField<DataTypes> &owner) const
		{
			if (!drawStrainEnergy || !vparams || !vparams->drawTool())
				return;
			if (!vparams->displayFlags().getShowForceFields())
				return;
			if (x.size() != stateEntryCount() || referenceRest.size() != stateEntryCount())
				return;

			const SectionStrains q = toSectionStrains(x, nRods, nSections);
			const std::vector<Transform> bases = currentRodBases(owner, true);
			const StartPoses starts = Cosserat::shell::rodStartPoses(q, bases, rodXNodes);
			const SectionStrains qRef = toSectionStrains(referenceRest, nRods, nSections);
			const StartPoses startsRef = Cosserat::shell::rodStartPoses(qRef, rodBases, rodXNodes);

		std::vector<sofa::type::Vec3> points;
		std::vector<double> scalars;
		// Preserve the user-selected local minimum while keeping sparse shells
		// visually smooth in both material directions.
		const auto adaptiveSamples = [](const unsigned int configured, const unsigned int patchCount) {
			constexpr unsigned int targetSamples = 48;
			constexpr unsigned int maxSamplesPerPatch = 24;
			const unsigned int required = std::max(
					1u, (targetSamples + std::max(1u, patchCount) - 1) / std::max(1u, patchCount));
			return std::min(maxSamplesPerPatch, std::max(configured, required));
		};
		const unsigned int axialSamples = adaptiveSamples(drawSamplesPerSection, nSections);
		const unsigned int transverseSamples = adaptiveSamples(drawSamplesPerStrip, stripCount());
		const std::size_t quadCount = static_cast<std::size_t>(stripCount())
									* nSections
									* axialSamples
									* transverseSamples;
		points.reserve(4 * quadCount);
		scalars.reserve(4 * quadCount);

		const auto addVertex = [&](const SectionStrains &qNow,
								   const StartPoses &startsNow,
								   const unsigned int strip,
								   const double xSample,
								   const double lambda) {
			const ShellState state = shellStrainAt(qNow, startsNow, strip, xSample, lambda);
			const double e = drawOverlayScalarAt(qNow, startsNow, qRef, startsRef, strip, xSample, lambda);
			points.push_back(toSofaVec3(state.g.r));
			scalars.push_back(e);
		};

		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double x0 = static_cast<double>(sec) / static_cast<double>(nSections);
				const double x1 = static_cast<double>(sec + 1) / static_cast<double>(nSections);
				for (unsigned int ia = 0; ia < axialSamples; ++ia) {
					const double a0 = static_cast<double>(ia) / axialSamples;
					const double a1 = static_cast<double>(ia + 1) / axialSamples;
					const double xa = (1.0 - a0) * x0 + a0 * x1;
					const double xb = (1.0 - a1) * x0 + a1 * x1;
					for (unsigned int il = 0; il < transverseSamples; ++il) {
						const double l0 = static_cast<double>(il) / transverseSamples;
						const double l1 = static_cast<double>(il + 1) / transverseSamples;
						addVertex(q, starts, strip, xa, l0);
						addVertex(q, starts, strip, xa, l1);
						addVertex(q, starts, strip, xb, l1);
						addVertex(q, starts, strip, xb, l0);
					}
				}
			}
			}

			if (!points.empty()) {
				double minValue = drawEnergyMin;
			double maxValue = drawEnergyMax;
			if (drawAutoRange) {
				minValue = 0.0;
				maxValue = 0.0;
				for (const double value : scalars)
					if (std::isfinite(value))
						maxValue = std::max(maxValue, value);
				maxValue *= 1.05;
			}
			if (!(maxValue > minValue)) {
				minValue = 0.0;
				maxValue = 1.0;
			}
			std::vector<sofa::type::RGBAColor> colors;
			colors.reserve(scalars.size());
			for (const double value : scalars)
				colors.push_back(energyColor(value, minValue, maxValue, drawOverlayAlpha));

			auto *drawTool = vparams->drawTool();
			const auto stateLifeCycle = drawTool->makeStateLifeCycle();
			drawTool->setLightingEnabled(false);
			drawTool->drawQuads(points, colors);
			drawTool->setLightingEnabled(true);
		}
	}

	ExactStepCache buildExactStepCache(const std::vector<std::vector<Vec6d>> &q) const
	{
			ExactStepCache cache(nRods, std::vector<ExactSectionStep>(nSections));
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = sectionLength(rod, sec);
				cache[rod][sec].P = adjointExpSE3(q[rod][sec], -Lk);
				cache[rod][sec].Jloc = Lk * rightJacobianSE3(Lk * q[rod][sec]);
			}
		}
		return cache;
	}

	ExactPointCache buildExactPointStepCache(const std::vector<std::vector<Vec6d>> &q,
											 const std::vector<std::vector<Transform>> &starts) const
	{
		constexpr double a = 0.57735026918962576451;
		const std::array<double, 2> abscissae{-a, a};
		ExactPointCache cache(nRods, std::vector<ExactPointStep>(static_cast<std::size_t>(2 * nSections)));
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = sectionLength(rod, sec);
				for (std::size_t shIndex = 0; shIndex < abscissae.size(); ++shIndex) {
					const double s = 0.5 * Lk * (1.0 + abscissae[shIndex]);
					const std::size_t point = static_cast<std::size_t>(2 * sec) + shIndex;
					const Transform local = se3Exp(q[rod][sec], s);
					cache[rod][point].P = adjointSE3(inverseTransform(local));
					cache[rod][point].Jloc = s * rightJacobianSE3(s * q[rod][sec]);
					cache[rod][point].state.rod = rod;
					cache[rod][point].state.section = sec;
					cache[rod][point].state.s = s;
					cache[rod][point].state.xi = q[rod][sec];
					cache[rod][point].state.g = multiply(starts[rod][sec], local);
				}
			}
		}
		return cache;
	}

	RodPointCache rodPointCacheFromExactPointSteps(const ExactPointCache &exactPointSteps) const
	{
		RodPointCache cache(nRods, std::vector<RodState>(static_cast<std::size_t>(2 * nSections)));
		for (unsigned int rod = 0; rod < nRods && rod < exactPointSteps.size(); ++rod) {
			const std::size_t count = std::min(cache[rod].size(), exactPointSteps[rod].size());
			for (std::size_t point = 0; point < count; ++point)
				cache[rod][point] = exactPointSteps[rod][point].state;
		}
		return cache;
	}

	RodPointCache buildRodPointCache(const std::vector<std::vector<Vec6d>> &q,
									 const std::vector<std::vector<Transform>> &starts) const
	{
		constexpr double a = 0.57735026918962576451;
		const std::array<double, 2> abscissae{-a, a};
		RodPointCache cache(nRods, std::vector<RodState>(static_cast<std::size_t>(2 * nSections)));
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = sectionLength(rod, sec);
				for (std::size_t shIndex = 0; shIndex < abscissae.size(); ++shIndex) {
					const double s = 0.5 * Lk * (1.0 + abscissae[shIndex]);
					const std::size_t point = static_cast<std::size_t>(2 * sec) + shIndex;
					RodState state;
					state.rod = rod;
					state.section = sec;
					state.s = s;
					state.xi = q[rod][sec];
					state.g = multiply(starts[rod][sec], se3Exp(state.xi, s));
					cache[rod][point] = state;
				}
			}
		}
		return cache;
	}

	std::pair<std::vector<MatX6d>, std::vector<MatX6d>>
	zetaTraceExactLocal(const std::vector<std::vector<Vec6d>> &q,
						const unsigned int rod,
						const std::vector<int> &active,
						const std::vector<std::array<int, 6>> &sectionLocals,
						const ExactStepCache &exactSteps) const
	{
		SOFA_UNUSED(q);
		const Eigen::Index m = static_cast<Eigen::Index>(active.size());
		MatX6d zetaStart = MatX6d::Zero(m, 6);
		std::vector<MatX6d> starts;
		std::vector<MatX6d> ends;
		starts.reserve(nSections);
		ends.reserve(nSections);

		for (unsigned int sec = 0; sec < nSections; ++sec) {
			starts.push_back(zetaStart);
			const auto &secLocal = sectionLocals[sec];
			const Mat6d &P = exactSteps[rod][sec].P;
			const Mat6d &Jloc = exactSteps[rod][sec].Jloc;
			MatX6d zetaEnd = zetaStart * P.transpose();
			addLocalDxiNT(zetaEnd, secLocal, Jloc);
			ends.push_back(zetaEnd);
			zetaStart = zetaEnd;
		}
		return {starts, ends};
	}

	std::vector<MatX6d> zetaTraceExactCompactRod(const std::vector<std::vector<Vec6d>> &q,
												 const unsigned int rod,
												 const ExactStepCache &exactSteps) const
	{
		SOFA_UNUSED(q);
		const Eigen::Index r = rodDofCount();
		MatX6d zetaStart = MatX6d::Zero(r, 6);
		std::vector<MatX6d> starts;
		starts.reserve(nSections);

		for (unsigned int sec = 0; sec < nSections; ++sec) {
			const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (sec + 1));
			starts.push_back(zetaStart.topRows(prefixRows));
			const Mat6d &P = exactSteps[rod][sec].P;
			const Mat6d &Jloc = exactSteps[rod][sec].Jloc;
			MatX6d zetaEnd = zetaStart * P.transpose();
			addSectionDxiNT(zetaEnd, sec, Jloc, r);
			zetaStart = zetaEnd;
		}
		return starts;
	}

	SecondTrace zetaTraceTaylor1SecondCompactRod(const std::vector<std::vector<Vec6d>> &q,
													 const unsigned int rod,
													 const AdCache &adCache) const
	{
		SOFA_UNUSED(q);
		return Cosserat::shell::buildTaylor1SecondRodTrace(
				rod, rodDofCount(), adCache,
				[this](const unsigned int r, const unsigned int s) { return sectionLength(r, s); },
				[this](const int c) { return adBasisMatrices[static_cast<std::size_t>(c)]; }, true);
	}

	RodCompactTraceCache buildRodCompactTraceCache(const std::vector<std::vector<Vec6d>> &q,
												   const AdCache &adCache,
												   const ExactStepCache &exactSteps) const
	{
		RodCompactTraceCache cache(nRods);
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			cache[rod].exactStarts = zetaTraceExactCompactRod(q, rod, exactSteps);
			if (!useEnergyGradientResidual)
				cache[rod].second = zetaTraceTaylor1SecondCompactRod(q, rod, adCache);
		}
		return cache;
	}

	std::vector<MatX6d> compactTraceStarts(const std::vector<MatX6d> &starts,
										   const Eigen::Index rowOffset) const
	{
		std::vector<MatX6d> out;
		out.reserve(nSections);
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (sec + 1));
			out.push_back(starts[sec].middleRows(rowOffset, prefixRows));
		}
		return out;
	}

	SecondTrace compactSecondTrace(const SecondTrace &trace, const Eigen::Index rowOffset) const
	{
		SecondTrace out;
		out.zetaStarts.reserve(nSections);
		out.ZStarts.reserve(nSections);
		for (unsigned int sec = 0; sec < nSections; ++sec) {
			const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (sec + 1));
			out.zetaStarts.push_back(trace.zetaStarts[sec].middleRows(rowOffset, prefixRows));
			Tensor6 Z(prefixRows);
			for (int i = 0; i < 6; ++i)
				Z.a[i] = trace.ZStarts[sec].a[i].block(rowOffset, rowOffset, prefixRows, prefixRows);
			out.ZStarts.push_back(std::move(Z));
		}
		return out;
	}

	ZetaFirst zetaExactCompactAtGauss(const std::vector<std::vector<Vec6d>> &q,
									  const unsigned int rod,
									  const GaussPoint &gp,
									  const Eigen::Index prefixRows,
									  const std::vector<MatX6d> &traceStarts,
									  const ExactPointCache &exactPointSteps) const
	{
		SOFA_UNUSED(q);
		const ExactPointStep &step = exactPointSteps[rod][gp.axialPoint];

		ZetaFirst out;
		out.zetaStart = traceStarts[gp.section];
		out.zeta = out.zetaStart * step.P.transpose();
		addSectionDxiNT(out.zeta, gp.section, step.Jloc, prefixRows);
		return out;
	}

	std::pair<std::vector<MatX6d>, std::vector<MatX6d>>
	zetaTraceTaylor1Local(const std::vector<std::vector<Vec6d>> &q,
						  const unsigned int rod,
						  const std::vector<std::array<int, 6>> &sectionLocals,
						  const Eigen::Index m,
						  const AdCache &adCache) const
	{
		return Cosserat::shell::buildTaylor1LocalTrace(
				q, rod, m, adCache,
				[this](const unsigned int r, const unsigned int s) { return sectionLength(r, s); },
				[&sectionLocals](const unsigned int s) { return sectionLocals[s]; });
	}

	ZetaFirst zetaTaylor1LocalAtGauss(const std::vector<std::vector<Vec6d>> &q,
									  const unsigned int rod,
									  const GaussPoint &gp,
									  const std::vector<std::array<int, 6>> &sectionLocals,
									  const Eigen::Index,
									  const std::vector<MatX6d> &traceStarts,
									  const AdCache &adCache) const
	{
		SOFA_UNUSED(q);
		const Mat6d &A = adCache[rod][gp.section];
		const auto &secLocal = sectionLocals[gp.section];
		const double s = localS(gp, rod);
		ZetaFirst out;
		out.zetaStart = traceStarts[gp.section];
		out.zeta = Cosserat::shell::evaluateTaylor1Local(out.zetaStart, A, s, secLocal);
		out.dzetaDs = -out.zetaStart * A.transpose();
		addLocalDxiNT(out.dzetaDs, secLocal, Mat6d::Identity() - s * A);
		return out;
	}

	SecondTrace zetaTraceTaylor1SecondLocal(const std::vector<std::vector<Vec6d>> &q,
											const unsigned int rod,
											const std::vector<std::array<int, 6>> &sectionLocals,
											const Eigen::Index m,
											const AdCache &adCache) const
	{
		SOFA_UNUSED(q);
		return Cosserat::shell::buildTaylor1SecondLocalTrace(
				rod, m, adCache,
				[this](const unsigned int r, const unsigned int s) { return sectionLength(r, s); },
				[&sectionLocals](const unsigned int s) { return sectionLocals[s]; },
				[this](const int c) { return adBasisMatrices[static_cast<std::size_t>(c)]; });
	}

	StripAssemblyContext buildStripContext(const std::vector<std::vector<Vec6d>> &q,
										   const AdCache &adCache,
										   const unsigned int strip,
										   const bool needTangent,
										   const ExactStepCache &exactSteps,
										   const RodCompactTraceCache &compactTraceCache) const
	{
		const StripTopologyContext &topo = stripTopologyCache[strip];
		const auto [left, right] = std::pair<unsigned int, unsigned int>{topo.leftRod, topo.rightRod};
		StripAssemblyContext context;
		context.strip = strip;
		context.leftRod = left;
		context.rightRod = right;
		context.active = topo.active;
		context.activePos = topo.activePos;
		context.m = topo.m;
		context.leftSectionLocals = topo.leftSectionLocals;
		context.rightSectionLocals = topo.rightSectionLocals;
		if (needTangent) {
			if (compactTraceCache.size() == nRods) {
				context.leftCompact = &compactTraceCache[left];
				context.rightCompact = &compactTraceCache[right];
			} else {
				context.exactLeft = zetaTraceExactLocal(q, left, context.active, topo.leftSectionLocals, exactSteps);
				context.exactRight = zetaTraceExactLocal(q, right, context.active, topo.rightSectionLocals, exactSteps);
				context.secondLeft = zetaTraceTaylor1SecondLocal(q, left, topo.leftSectionLocals, context.m, adCache);
				context.secondRight = zetaTraceTaylor1SecondLocal(q, right, topo.rightSectionLocals, context.m, adCache);
				const Eigen::Index r = rodDofCount();
				context.exactCompactLeftStarts = compactTraceStarts(context.exactLeft.first, 0);
				context.exactCompactRightStarts = compactTraceStarts(context.exactRight.first, r);
				context.secondCompactLeft = compactSecondTrace(context.secondLeft, 0);
				context.secondCompactRight = compactSecondTrace(context.secondRight, r);
			}
		} else {
			context.taylorLeft = zetaTraceTaylor1Local(q, left, topo.leftSectionLocals, context.m, adCache);
			context.taylorRight = zetaTraceTaylor1Local(q, right, topo.rightSectionLocals, context.m, adCache);
		}
		return context;
	}

	ZetaSecond zetaTaylor1SecondCompactAtGauss(const std::vector<std::vector<Vec6d>> &q,
											   const unsigned int rod,
											   const GaussPoint &gp,
											   const Eigen::Index prefixRows,
											   const SecondTrace &trace,
											   const AdCache &adCache) const
	{
		SOFA_UNUSED(q);
		const Mat6d &A = adCache[rod][gp.section];
		const double s = localS(gp, rod);
		const Mat6d M = Mat6d::Identity() - s * A;
		const Mat6d N = s * Mat6d::Identity() - 0.5 * s * s * A;

		ZetaSecond out;
		out.zetaStart = trace.zetaStarts[gp.section];
		out.zeta = out.zetaStart * M.transpose();
		addSectionDxiNT(out.zeta, gp.section, N, prefixRows);
		out.dzetaDs = -out.zetaStart * A.transpose();
		addSectionDxiNT(out.dzetaDs, gp.section, Mat6d::Identity() - s * A, prefixRows);

		const Tensor6 &ZStart = trace.ZStarts[gp.section];
		out.Z = matmulLast6(ZStart, M.transpose());
		out.dZDs = matmulLast6(ZStart, -A.transpose());

		const Eigen::Index sectionBase = static_cast<Eigen::Index>(gp.section * 6);
		for (int c = 0; c < 6; ++c) {
			const Eigen::Index loc = sectionBase + c;
			if (loc < 0 || loc >= prefixRows)
				continue;
			const Mat6d dAj = adBasisMatrices[static_cast<std::size_t>(c)];
			const Mat6d dM = -s * dAj;
			const Mat6d dN = -0.5 * s * s * dAj;
			MatX6d addZ = out.zetaStart * dM.transpose();
			addSectionDxiNT(addZ, gp.section, dN, prefixRows);
			MatX6d addDZ = -out.zetaStart * dAj.transpose();
			addSectionDxiNT(addDZ, gp.section, -s * dAj, prefixRows);
			addMatrixToTensorColumn(out.Z, loc, addZ);
			addMatrixToTensorColumn(out.dZDs, loc, addDZ);
		}
		return out;
	}

	Mat12x jacobianXiAnalyticCompact(const std::vector<std::vector<Vec6d>> &q,
									 const std::vector<std::vector<Transform>> &starts,
									 const ExactPointCache &exactPointSteps,
									 const GaussPoint &gp,
									 const ShellState &state,
									 const StripAssemblyContext &context,
									 const Eigen::Index prefixRows) const
	{
		const auto &leftExactStarts = context.leftCompact
										  ? context.leftCompact->exactStarts
										  : context.exactCompactLeftStarts;
		const auto &rightExactStarts = context.rightCompact
										   ? context.rightCompact->exactStarts
										   : context.exactCompactRightStarts;
		const ZetaFirst z0 = zetaExactCompactAtGauss(
				q, state.leftRod, gp, prefixRows, leftExactStarts, exactPointSteps);
		const ZetaFirst z1 = zetaExactCompactAtGauss(
				q, state.rightRod, gp, prefixRows, rightExactStarts, exactPointSteps);

		const Mat3d R0 = state.left.g.R;
		const Mat3d R1 = state.right.g.R;
		const Vec3d r0 = state.left.g.r;
		const Vec3d r1 = state.right.g.r;
		const Vec6d xi0 = state.left.xi;
		const Vec6d xi1 = state.right.xi;
		const Vec3d k0 = xi0.template segment<3>(0);
		const Vec3d G0 = xi0.template segment<3>(3);
		const Vec3d k1 = xi1.template segment<3>(0);
		const Vec3d G1 = xi1.template segment<3>(3);

		const Mat3d C = R0.transpose() * R1;
		const Vec3d theta = so3Log(C);
		const Vec3d lambdaTheta = state.lambda * theta;
		const Mat3d Arot = so3Exp(lambdaTheta);
		const Mat3d At = Arot.transpose();
		const Mat3d P = so3RightJacobianInv(theta);
		const Mat3d Jlam = so3RightJacobian(lambdaTheta);
		const SO3RightJacobianDerivativeCache dPCache = makeSO3RightJacobianDerivativeCache(theta);
		const SO3RightJacobianDerivativeCache dJlamCache = makeSO3RightJacobianDerivativeCache(lambdaTheta);
		const Mat3d Ct = C.transpose();
		const Vec3d relKappa = k1 - Ct * k0;
		const Vec3d relKappaTheta = P * relKappa;
		const Vec3d mvec = (1.0 - state.lambda) * G0 + state.lambda * (C * G1);
		const Vec3d nvec = R0.transpose() * (r1 - r0) / state.h;
		const Vec3d R0tDr = R0.transpose() * (r1 - r0);
		const Vec3d Ctk0 = Ct * k0;
		const Vec3d Atk0 = At * k0;
		const Vec3d Atmvec = At * mvec;
		const Vec3d Atnvec = At * nvec;
		const double invH = 1.0 / state.h;
		const Eigen::Index sectionBase = static_cast<Eigen::Index>(state.section * 6);
		const Vec3d zero = Vec3d::Zero();
		Mat12x B = Mat12x::Zero(12, 2 * prefixRows);

		const auto setCurrentSectionDirection = [&](const Eigen::Index local, Vec3d &dk, Vec3d &dG) {
			dk.setZero();
			dG.setZero();
			const Eigen::Index offset = local - sectionBase;
			if (offset >= 0 && offset < 3)
				dk[static_cast<int>(offset)] = 1.0;
			else if (offset >= 3 && offset < 6)
				dG[static_cast<int>(offset - 3)] = 1.0;
		};

		const auto fillColumn = [&](const Eigen::Index col,
									const Vec3d &omega0,
									const Vec3d &rho0,
									const Vec3d &omega1,
									const Vec3d &rho1,
									const Vec3d &dk0,
									const Vec3d &dG0,
									const Vec3d &dk1,
									const Vec3d &dG1) {
			const Vec3d c = omega1 - Ct * omega0;
			const Vec3d dtheta = P * c;
				const Vec3d lambdaDtheta = state.lambda * dtheta;
				Vec3d eta = Vec3d::Zero();
				if (!isExactlyZero(lambdaDtheta))
					eta.noalias() = Jlam * lambdaDtheta;
				const Mat3d dP = dRightJacobianInvSO3Cached(dPCache, dtheta);
				const Mat3d dJlam = dRightJacobianSO3Cached(dJlamCache, lambdaDtheta);
				const Vec3d dRelKappa = dk1 + c.cross(Ctk0) - Ct * dk0;

				const Vec3d deltaKappa1 = -eta.cross(Atk0)
										+ At * dk0
										+ state.lambda
										* (dJlam * relKappaTheta
										   + Jlam * (dP * relKappa + P * dRelKappa));
			const Vec3d dm = (1.0 - state.lambda) * dG0
							+ state.lambda * (C * c.cross(G1) + C * dG1);
			const Vec3d deltaGamma1 = -eta.cross(Atmvec) + At * dm;
			const Vec3d deltaKappa2 = invH * dtheta;
			const Vec3d dn = invH * (-omega0.cross(R0tDr) + C * rho1 - rho0);
			const Vec3d deltaGamma2 = -eta.cross(Atnvec) + At * dn;

			B.col(col) << deltaKappa1, deltaGamma1, deltaKappa2, deltaGamma2;
		};

		for (Eigen::Index j = 0; j < prefixRows; ++j) {
			const Vec3d omega0 = z0.zeta.template block<1, 3>(j, 0).transpose();
			const Vec3d rho0 = z0.zeta.template block<1, 3>(j, 3).transpose();
			Vec3d dk0;
			Vec3d dG0;
			setCurrentSectionDirection(j, dk0, dG0);
			fillColumn(j, omega0, rho0, zero, zero, dk0, dG0, zero, zero);
		}

		for (Eigen::Index j = 0; j < prefixRows; ++j) {
			const Vec3d omega1 = z1.zeta.template block<1, 3>(j, 0).transpose();
			const Vec3d rho1 = z1.zeta.template block<1, 3>(j, 3).transpose();
			Vec3d dk1;
			Vec3d dG1;
			setCurrentSectionDirection(j, dk1, dG1);
			fillColumn(prefixRows + j, zero, zero, omega1, rho1, zero, zero, dk1, dG1);
		}
		(void)starts;
		return B;
	}

	Cache buildCacheFirst(const std::vector<std::vector<Vec6d>> &q,
						  const std::vector<std::vector<Transform>> &starts,
						  const AdCache &adCache,
						  const GaussPoint &gp,
						  const ShellState &state,
						  const StripAssemblyContext &context,
						  const Vec12d &S) const
	{
		const Eigen::Index m = context.m;
		const ZetaFirst d0 = zetaTaylor1LocalAtGauss(
				q, state.leftRod, gp, context.leftSectionLocals, m, context.taylorLeft.first, adCache);
		const ZetaFirst d1 = zetaTaylor1LocalAtGauss(
				q, state.rightRod, gp, context.rightSectionLocals, m, context.taylorRight.first, adCache);

		Cache cache;
		cache.S = S;
		cache.zeta = (1.0 - state.lambda) * d0.zeta + state.lambda * d1.zeta;
		const MatX6d dzetaDx1 = (1.0 - state.lambda) * d0.dzetaDs + state.lambda * d1.dzetaDs;
		const MatX6d dzetaDx2 = (d1.zeta - d0.zeta) / state.h;
		cache.Axi1 = adSE3(state.xi1);
		cache.Axi2 = adSE3(state.xi2);
		cache.Bzeta = Mat12x::Zero(12, m);
		cache.Bzeta.topRows(6) = (dzetaDx1 + cache.zeta * cache.Axi1.transpose()).transpose();
		cache.Bzeta.bottomRows(6) = (dzetaDx2 + cache.zeta * cache.Axi2.transpose()).transpose();
		(void)starts;
		return cache;
	}

	Cache buildCacheSecond(const std::vector<std::vector<Vec6d>> &q,
						   const std::vector<std::vector<Transform>> &starts,
						   const AdCache &adCache,
						   const ExactPointCache &exactPointSteps,
						   const GaussPoint &gp,
						   const ShellState &state,
						   const StripAssemblyContext &context,
						   const Vec12d &S) const
	{
		Cache cache;
		cache.S = S;
		const Eigen::Index prefixRows = static_cast<Eigen::Index>(6 * (gp.section + 1));
		cache.compactRows = prefixRows;
		cache.Bpcs = jacobianXiAnalyticCompact(q, starts, exactPointSteps, gp, state, context, prefixRows);
		if (useEnergyGradientResidual)
			return cache;

		const SecondTrace &leftSecond = context.leftCompact
											? context.leftCompact->second
											: context.secondCompactLeft;
		const SecondTrace &rightSecond = context.rightCompact
											 ? context.rightCompact->second
											 : context.secondCompactRight;
		ZetaSecond d0 = zetaTaylor1SecondCompactAtGauss(
				q, state.leftRod, gp, prefixRows, leftSecond, adCache);
		ZetaSecond d1 = zetaTaylor1SecondCompactAtGauss(
				q, state.rightRod, gp, prefixRows, rightSecond, adCache);
		cache.Axi1 = adSE3(state.xi1);
		cache.Axi2 = adSE3(state.xi2);
		const double leftScale = 1.0 - state.lambda;
		const double rightScale = state.lambda;
		const double invH = 1.0 / state.h;
		cache.compactLeftScale = leftScale;
		cache.compactRightScale = rightScale;
		cache.compactInvH = invH;
		const Mat6d Axi1T = cache.Axi1.transpose();
		const Mat6d Axi2T = cache.Axi2.transpose();
		cache.compactZetaLeft = leftScale * d0.zeta;
		cache.compactZetaRight = rightScale * d1.zeta;
		cache.compactBzeta1Left = leftScale * d0.dzetaDs;
		cache.compactBzeta1Left.noalias() += cache.compactZetaLeft * Axi1T;
		cache.compactBzeta1Right = rightScale * d1.dzetaDs;
		cache.compactBzeta1Right.noalias() += cache.compactZetaRight * Axi1T;
		cache.compactBzeta2Left = -invH * d0.zeta;
		cache.compactBzeta2Left.noalias() += cache.compactZetaLeft * Axi2T;
		cache.compactBzeta2Right = invH * d1.zeta;
		cache.compactBzeta2Right.noalias() += cache.compactZetaRight * Axi2T;

		cache.compactZLeft = std::move(d0.Z);
		cache.compactZRight = std::move(d1.Z);
		cache.compactDZdx1Left = std::move(d0.dZDs);
		cache.compactDZdx1Right = std::move(d1.dZDs);
		return cache;
	}

	Tensor6 tensorAffine(const Tensor6 &a, const Tensor6 &b, const double lambda, const double h, const bool derivativeY) const
	{
		const Eigen::Index n = a.a[0].rows();
		Tensor6 out = Tensor6::zero(n);
		for (int i = 0; i < 6; ++i) {
			if (derivativeY)
				out.a[i] = (b.a[i] - a.a[i]) / h;
			else
				out.a[i] = (1.0 - lambda) * a.a[i] + lambda * b.a[i];
		}
		return out;
	}

	Tensor6 tensorAffineCompact(const Tensor6 &leftTensor,
								const Tensor6 &rightTensor,
								const double lambda,
								const double h,
								const bool derivativeY,
								const Eigen::Index prefixRows) const
	{
		const Eigen::Index r = rodDofCount();
		Tensor6 out = Tensor6::zero(2 * prefixRows);
		for (int i = 0; i < 6; ++i) {
			if (derivativeY) {
				out.a[i].topLeftCorner(prefixRows, prefixRows).noalias() =
						-leftTensor.a[i].block(0, 0, prefixRows, prefixRows) / h;
				out.a[i].bottomRightCorner(prefixRows, prefixRows).noalias() =
						rightTensor.a[i].block(r, r, prefixRows, prefixRows) / h;
			} else {
				out.a[i].topLeftCorner(prefixRows, prefixRows).noalias() =
						(1.0 - lambda) * leftTensor.a[i].block(0, 0, prefixRows, prefixRows);
				out.a[i].bottomRightCorner(prefixRows, prefixRows).noalias() =
						lambda * rightTensor.a[i].block(r, r, prefixRows, prefixRows);
			}
		}
		return out;
	}

	Vec6d compactSectionDirection(const Eigen::Index row,
								  const unsigned int section,
								  const Eigen::Index prefixRows) const
	{
		Vec6d out = Vec6d::Zero();
		const Eigen::Index base = static_cast<Eigen::Index>(section * 6);
		const Eigen::Index local = row >= prefixRows ? row - prefixRows : row;
		if (local >= base && local < base + 6)
			out[static_cast<int>(local - base)] = 1.0;
		return out;
	}
